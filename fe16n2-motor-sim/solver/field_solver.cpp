// Solves Ampere's law in 2D for the potential A with B = curl A, H = H(B) and div-free current J.
// Reads one case as plain words on standard input and prints results as lines of words. sim/field.py writes and reads both.
#include "materials.hpp"

#include <mfem.hpp>

#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using materials::Direction;
using materials::Material;
using materials::State;

struct Region
{
   int material = -1;
   double current_density = 0.0;
   bool around = false; // magnetized around the origin instead of along one direction
   Direction easy{1.0, 0.0};
   std::vector<double> windings; // current density per ampere in each winding
};

struct FixedEdge
{
   int boundary;
   double constant;
   Direction field; // potential of a uniform flux density is added to the constant
};

struct TiedEdges
{
   int follower, leader;
   double turn; // angle that brings the follower onto the leader
   double sign;
   double period = 0.0; // above zero: a sliding edge, which repeats with changed sign after this angle
};

// Surface current density * cos(pole_pairs * angle - phase) along a circle.
struct CurrentSheet
{
   int boundary;
   double pole_pairs, density, phase;
};

struct Step
{
   double current_scale, rotor_angle;
   std::vector<double> winding_currents;
};

struct FluxLoop
{
   double x, y, radius;
};

struct Case
{
   std::string mesh;
   std::vector<Material> materials;
   std::map<int, Region> regions;
   std::vector<FixedEdge> fixed;
   std::vector<TiedEdges> tied;
   std::vector<CurrentSheet> sheets;
   std::vector<Step> steps;
   std::size_t windings = 0;
   bool respond = false; // also report how the field answers a small change of each winding's current
   std::vector<std::array<double, 2>> points;
   std::vector<FluxLoop> loops;
   std::vector<std::array<double, 2>> tangents;
   std::string potential_file;
};

template <typename T> T Read(std::istream &in, const std::string &what)
{
   T value;
   if (!(in >> value)) { throw std::runtime_error("cannot read " + what); }
   return value;
}

Material ReadMaterial(std::istream &in)
{
   const auto kind = Read<std::string>(in, "material kind");
   const auto number = [&] { return Read<double>(in, kind); };
   if (kind == "linear") { return materials::Linear{number()}; }
   if (kind == "arctan_steel") { const double js = number(); return materials::ArctanSteel{js, number()}; }
   if (kind == "magnet")
   {
      const double br = number(), mu = number(), knee = number();
      return materials::Magnet{br, mu, knee, number()};
   }
   if (kind == "table")
   {
      materials::TabulatedSteel steel;
      const int count = Read<int>(in, "table size");
      for (int i = 0; i < count; i++)
      {
         steel.b.push_back(number());
         steel.h.push_back(number());
         steel.slope.push_back(number());
      }
      return steel;
   }
   throw std::runtime_error("unknown material " + kind);
}

Case ReadCase(std::istream &in)
{
   Case problem;
   for (std::string word; in >> word;)
   {
      const auto number = [&] { return Read<double>(in, word); };
      const auto integer = [&] { return Read<int>(in, word); };
      if (word == "mesh") { problem.mesh = Read<std::string>(in, word); }
      else if (word == "material") { problem.materials.push_back(ReadMaterial(in)); }
      else if (word == "region")
      {
         Region &region = problem.regions[integer()];
         region.material = integer();
         region.current_density = number();
         region.around = integer() == 1;
         region.easy[0] = number();
         region.easy[1] = number();
      }
      else if (word == "fix")
      {
         FixedEdge edge{};
         edge.boundary = integer();
         edge.constant = number();
         edge.field[0] = number();
         edge.field[1] = number();
         problem.fixed.push_back(edge);
      }
      else if (word == "tie")
      {
         TiedEdges edges{};
         edges.follower = integer();
         edges.leader = integer();
         edges.turn = number();
         edges.sign = number();
         problem.tied.push_back(edges);
      }
      else if (word == "slide")
      {
         TiedEdges edges{};
         edges.follower = integer();
         edges.leader = integer();
         edges.sign = 1.0;
         edges.period = number();
         problem.tied.push_back(edges);
      }
      else if (word == "sheet")
      {
         CurrentSheet sheet{};
         sheet.boundary = integer();
         sheet.pole_pairs = number();
         sheet.density = number();
         sheet.phase = number();
         problem.sheets.push_back(sheet);
      }
      else if (word == "winding")
      {
         const auto winding = static_cast<std::size_t>(integer());
         auto &densities = problem.regions.at(integer()).windings;
         if (densities.size() <= winding) { densities.resize(winding + 1, 0.0); }
         densities[winding] = number();
         problem.windings = std::max(problem.windings, winding + 1);
      }
      else if (word == "respond") { problem.respond = true; }
      else if (word == "step")
      {
         Step step{};
         step.current_scale = number();
         step.rotor_angle = number();
         step.winding_currents.resize(static_cast<std::size_t>(integer()));
         for (double &current : step.winding_currents) { current = number(); }
         problem.steps.push_back(step);
      }
      else if (word == "point") { const double x = number(); problem.points.push_back({x, number()}); }
      else if (word == "loop")
      {
         const double x = number(), y = number();
         problem.loops.push_back({x, y, number()});
      }
      else if (word == "tangent") { const double x = number(); problem.tangents.push_back({x, number()}); }
      else if (word == "potential_file") { problem.potential_file = Read<std::string>(in, word); }
      else { throw std::runtime_error("unknown word " + word); }
   }
   for (auto &[number, region] : problem.regions) { region.windings.resize(problem.windings, 0.0); }
   for (Step &step : problem.steps)
   {
      if (step.winding_currents.size() > problem.windings) { throw std::runtime_error("a step has more currents than windings"); }
      step.winding_currents.resize(problem.windings, 0.0);
   }
   return problem;
}

const mfem::IntegrationRule &Rule(const mfem::ElementTransformation &element)
{
   return mfem::IntRules.Get(element.GetGeometryType(), 5);
}

// B = curl A = (dA/dy, -dA/dx) from the values of A at an element's nodes.
class ElementField
{
public:
   ElementField(const mfem::FiniteElement &shape, mfem::ElementTransformation &element)
      : shape_(shape), element_(element), slopes_(shape.GetDof(), 2) {}

   void At(const mfem::IntegrationPoint &point)
   {
      element_.SetIntPoint(&point);
      shape_.CalcPhysDShape(element_, slopes_);
   }
   double Curl(int node, int axis) const { return axis == 0 ? slopes_(node, 1) : -slopes_(node, 0); }

   std::array<double, 2> FluxDensity(const mfem::Vector &potential) const
   {
      std::array<double, 2> b{0.0, 0.0};
      for (int i = 0; i < potential.Size(); i++)
      {
         b[0] += potential(i) * Curl(i, 0);
         b[1] += potential(i) * Curl(i, 1);
      }
      return b;
   }

private:
   const mfem::FiniteElement &shape_;
   mfem::ElementTransformation &element_;
   mfem::DenseMatrix slopes_;
};

class FieldProblem
{
public:
   FieldProblem(const Case &problem)
      : case_(problem), mesh_(problem.mesh, 1, 0, false), elements_(2, 2), space_(&mesh_, &elements_), potential_(space_.GetVSize())
   {
      if (mesh_.CheckElementOrientation(false) > 0) { throw std::runtime_error("the mesh has clockwise triangles"); }
      for (int e = 0; e < mesh_.GetNE(); e++)
      {
         const auto found = case_.regions.find(mesh_.GetAttribute(e));
         if (found == case_.regions.end()) { throw std::runtime_error("a mesh region has no material"); }
         region_of_.push_back(&found->second);
      }
      potential_ = 0.0;
      PrepareElements();
      PrepareSheets();
      LocatePoints();
   }

   struct Outcome
   {
      bool converged = false;
      std::vector<double> residuals;
   };

   // Starts from the previous step's field, so that a small change of current or angle needs few iterations.
   Outcome Solve(const Step &wanted)
   {
      Outcome outcome;
      now_ = wanted;
      BuildConstraints();
      const double reference = ReferenceLoad();
      mfem::Vector residual(free_count_), step(free_count_), trial(potential_.Size());
      std::unique_ptr<mfem::SparseMatrix> matrix;
      Assemble(potential_, residual, &matrix);
      double previous = std::numeric_limits<double>::infinity();
      for (int iteration = 0; iteration <= max_iterations; iteration++)
      {
         const double size = residual.Norml2();
         outcome.residuals.push_back(size);
         const double relative = size / reference;
         if (size == 0.0 || relative < 1e-11 || (relative < 1e-10 && size > 0.1 * previous))
         {
            outcome.converged = true;
            break;
         }
         if (iteration == max_iterations) { break; }
         previous = size;
         mfem::UMFPackSolver direct;
         direct.SetOperator(*matrix);
         direct.Mult(residual, step);
         step *= -1.0;
         TakeStep(step, trial, residual, matrix);
      }
      return outcome;
   }

   // Each magnet point keeps the strongest opposing field it has seen.
   void RememberWorstField()
   {
      ForEachPoint([&](const PointData &point)
      {
         if (IsMagnet(point.element))
         {
            const auto h = materials::Strength(MaterialOf(point.element), point.b, point.easy, point.state);
            point.state.worst = std::min(point.state.worst, h[0] * point.easy[0] + h[1] * point.easy[1]);
         }
      });
   }

   void ReportAreas()
   {
      std::map<int, double> area;
      ForEachPoint([&](const PointData &point) { area[mesh_.GetAttribute(point.element)] += point.weight; });
      for (const auto &[region, size] : area) { std::cout << "area " << region << ' ' << size << '\n'; }
   }

   void Report()
   {
      ReportWork();
      ReportMagnets();
      ReportPoints("point", potential_);
      ReportLoops();
      ReportWindings();
      ReportSlidingEdges();
      if (case_.respond) { ReportResponses(); }
      if (!case_.potential_file.empty())
      {
         std::ofstream file(case_.potential_file);
         file.precision(17);
         potential_.Print(file, 1);
      }
   }

private:
   static constexpr int max_iterations = 60;

   static constexpr std::size_t nodes_per_element = 6; // triangles of second order

   // Everything about an integration point that does not change while the field is sought.
   struct FixedPoint
   {
      std::array<std::array<double, 2>, nodes_per_element> curl;
      std::array<double, nodes_per_element> shape;
      Direction easy;
      double weight, x, y;
      State state;
   };

   struct ElementData
   {
      std::array<int, nodes_per_element> dofs;
      std::vector<FixedPoint> points;
   };

   struct PointData
   {
      int element;
      std::array<double, 2> b;
      Direction easy;
      State &state;
      double weight;
      double potential;
      double x, y;
   };

   void PrepareElements()
   {
      mfem::Array<int> dofs;
      mfem::Vector shape(nodes_per_element), x(2);
      for (int e = 0; e < mesh_.GetNE(); e++)
      {
         ElementData data;
         space_.GetElementDofs(e, dofs);
         if (dofs.Size() != static_cast<int>(nodes_per_element)) { throw std::runtime_error("the mesh must be made of triangles"); }
         std::copy(dofs.begin(), dofs.end(), data.dofs.begin());
         mfem::ElementTransformation &element = *mesh_.GetElementTransformation(e);
         ElementField field(*space_.GetFE(e), element);
         const mfem::IntegrationRule &rule = Rule(element);
         for (int q = 0; q < rule.GetNPoints(); q++)
         {
            const mfem::IntegrationPoint &place = rule.IntPoint(q);
            FixedPoint point;
            field.At(place);
            element.Transform(place, x);
            space_.GetFE(e)->CalcShape(place, shape);
            for (std::size_t i = 0; i < nodes_per_element; i++)
            {
               const int node = static_cast<int>(i);
               point.curl[i] = {field.Curl(node, 0), field.Curl(node, 1)};
               point.shape[i] = shape(node);
            }
            point.easy = EasyDirection(e, x(0), x(1));
            point.weight = place.weight * element.Weight();
            point.x = x(0);
            point.y = x(1);
            data.points.push_back(point);
         }
         elements_data_.push_back(std::move(data));
      }
   }

   static std::array<double, 2> FluxDensity(const ElementData &element, const FixedPoint &point, const mfem::Vector &potential)
   {
      std::array<double, 2> b{0.0, 0.0};
      for (std::size_t i = 0; i < nodes_per_element; i++)
      {
         b[0] += potential(element.dofs[i]) * point.curl[i][0];
         b[1] += potential(element.dofs[i]) * point.curl[i][1];
      }
      return b;
   }

   const Material &MaterialOf(int element) const
   {
      return case_.materials.at(static_cast<std::size_t>(region_of_[static_cast<std::size_t>(element)]->material));
   }
   bool IsMagnet(int element) const { return std::holds_alternative<materials::Magnet>(MaterialOf(element)); }

   Direction EasyDirection(int element, double x, double y) const
   {
      const Region &region = *region_of_[static_cast<std::size_t>(element)];
      if (!region.around) { return region.easy; }
      const double r = std::hypot(x, y);
      return {-y / r, x / r};
   }

   void ElementValues(int element, const mfem::Vector &all, mfem::Array<int> &dofs, mfem::Vector &values) const
   {
      space_.GetElementDofs(element, dofs);
      all.GetSubVector(dofs, values);
   }

   template <typename Action> void ForEachPoint(const Action &action)
   {
      for (int e = 0; e < mesh_.GetNE(); e++)
      {
         ElementData &element = elements_data_[static_cast<std::size_t>(e)];
         for (FixedPoint &point : element.points)
         {
            double potential = 0.0;
            for (std::size_t i = 0; i < nodes_per_element; i++) { potential += potential_(element.dofs[i]) * point.shape[i]; }
            action(PointData{e, FluxDensity(element, point, potential_), point.easy, point.state, point.weight, potential, point.x, point.y});
         }
      }
   }

   struct EdgeNode
   {
      int dof;
      double x, y;
   };

   std::vector<EdgeNode> NodesOn(int boundary) const
   {
      std::map<int, EdgeNode> nodes;
      mfem::Array<int> dofs;
      mfem::Vector x(2);
      for (int e = 0; e < mesh_.GetNBE(); e++)
      {
         if (mesh_.GetBdrAttribute(e) != boundary) { continue; }
         space_.GetBdrElementDofs(e, dofs);
         mfem::ElementTransformation &edge = *space_.GetBdrElementTransformation(e);
         const mfem::IntegrationRule &local = space_.GetBE(e)->GetNodes();
         for (int i = 0; i < dofs.Size(); i++)
         {
            edge.Transform(local.IntPoint(i), x);
            nodes[dofs[i]] = {dofs[i], x(0), x(1)};
         }
      }
      if (nodes.empty()) { throw std::runtime_error("no mesh edges on boundary " + std::to_string(boundary)); }
      std::vector<EdgeNode> result;
      for (const auto &[dof, node] : nodes) { result.push_back(node); }
      return result;
   }

   // Tied unknowns share one value up to sign. A chain that ties an unknown to minus itself makes it zero.
   struct Chain
   {
      std::vector<int> parent;
      std::vector<double> sign;
      std::vector<bool> zero;

      explicit Chain(int count)
         : parent(static_cast<std::size_t>(count)), sign(static_cast<std::size_t>(count), 1.0), zero(static_cast<std::size_t>(count), false)
      {
         std::iota(parent.begin(), parent.end(), 0);
      }
      std::pair<int, double> Root(int i) const
      {
         double s = 1.0;
         while (parent[static_cast<std::size_t>(i)] != i)
         {
            s *= sign[static_cast<std::size_t>(i)];
            i = parent[static_cast<std::size_t>(i)];
         }
         return {i, s};
      }
      void Join(int a, int b, double s)
      {
         const auto [root_a, sign_a] = Root(a);
         const auto [root_b, sign_b] = Root(b);
         const auto ra = static_cast<std::size_t>(root_a), rb = static_cast<std::size_t>(root_b);
         if (root_a == root_b) { zero[ra] = zero[ra] || sign_a * s * sign_b < 0.0; return; }
         parent[ra] = root_b;
         sign[ra] = sign_a * s * sign_b;
         zero[rb] = zero[rb] || zero[ra];
      }
   };

   static EdgeNode Turned(const EdgeNode &node, double angle)
   {
      const double c = std::cos(angle), s = std::sin(angle);
      return {node.dof, c * node.x - s * node.y, s * node.x + c * node.y};
   }

   void Tie(const TiedEdges &edges, Chain &chain) const
   {
      const auto followers = NodesOn(edges.follower), leaders = NodesOn(edges.leader);
      if (followers.size() != leaders.size()) { throw std::runtime_error("tied edges have different numbers of nodes"); }
      for (const EdgeNode &node : followers)
      {
         double turn = edges.turn, sign = edges.sign;
         if (edges.period > 0.0)
         {
            // The rotor keeps its own coordinates. A stator node meets the rotor node that lies back by the rotor angle.
            const double periods = std::round((std::atan2(node.y, node.x) - now_.rotor_angle) / edges.period);
            turn = -now_.rotor_angle - periods * edges.period;
            if (std::fmod(std::abs(periods), 2.0) == 1.0) { sign = -sign; }
         }
         const EdgeNode place = Turned(node, turn);
         const auto near = [&](const EdgeNode &other) { return std::hypot(other.x - place.x, other.y - place.y) < 1e-9; };
         const auto match = std::find_if(leaders.begin(), leaders.end(), near);
         if (match == leaders.end()) { throw std::runtime_error("a node on a tied edge has no partner"); }
         if (std::find_if(match + 1, leaders.end(), near) != leaders.end()) { throw std::runtime_error("a node on a tied edge has two partners"); }
         chain.Join(node.dof, match->dof, sign);
      }
   }

   void BuildConstraints()
   {
      const int count = space_.GetVSize();
      Chain chain(count);
      for (const TiedEdges &edges : case_.tied) { Tie(edges, chain); }
      std::map<int, double> fixed;
      for (const FixedEdge &edge : case_.fixed)
      {
         for (const EdgeNode &node : NodesOn(edge.boundary))
         {
            const auto [root, sign] = chain.Root(node.dof);
            fixed[root] = sign * (edge.constant + edge.field[0] * node.y - edge.field[1] * node.x);
         }
      }
      std::vector<int> number(static_cast<std::size_t>(count), -1);
      free_count_ = 0;
      for (int i = 0; i < count; i++)
      {
         const auto k = static_cast<std::size_t>(i);
         if (chain.parent[k] == i && !chain.zero[k] && !fixed.count(i)) { number[k] = free_count_++; }
      }
      spread_ = std::make_unique<mfem::SparseMatrix>(count, free_count_);
      const mfem::Vector before(potential_);
      potential_ = 0.0;
      for (int i = 0; i < count; i++)
      {
         const auto [root, sign] = chain.Root(i);
         const int column = number[static_cast<std::size_t>(root)];
         if (column >= 0) 
         {
            spread_->Add(i, column, sign);
            potential_(i) = sign * before(root);
         }
         else if (fixed.count(root)) { potential_(i) = sign * fixed.at(root); }
      }
      spread_->Finalize();
   }

   double CurrentDensity(int element) const
   {
      const Region &region = *region_of_[static_cast<std::size_t>(element)];
      return std::inner_product(region.windings.begin(), region.windings.end(), now_.winding_currents.begin(),
                                now_.current_scale * region.current_density);
   }

   void PrepareSheets()
   {
      sheet_load_.SetSize(space_.GetVSize());
      sheet_load_ = 0.0;
      mfem::Array<int> dofs;
      mfem::Vector x(2), shape;
      for (const CurrentSheet &sheet : case_.sheets)
      {
         for (int e = 0; e < mesh_.GetNBE(); e++)
         {
            if (mesh_.GetBdrAttribute(e) != sheet.boundary) { continue; }
            space_.GetBdrElementDofs(e, dofs);
            mfem::ElementTransformation &edge = *space_.GetBdrElementTransformation(e);
            const mfem::IntegrationRule &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 7);
            shape.SetSize(dofs.Size());
            for (int q = 0; q < rule.GetNPoints(); q++)
            {
               const mfem::IntegrationPoint &place = rule.IntPoint(q);
               edge.SetIntPoint(&place);
               edge.Transform(place, x);
               space_.GetBE(e)->CalcShape(place, shape);
               const double density = sheet.density * std::cos(sheet.pole_pairs * std::atan2(x(1), x(0)) - sheet.phase);
               for (int i = 0; i < dofs.Size(); i++) { sheet_load_(dofs[i]) += place.weight * edge.Weight() * density * shape(i); }
            }
         }
      }
   }

   // Residual of the weak form: integral of H(curl A) . curl v - J v, and its derivative when a matrix is wanted.
   void Assemble(const mfem::Vector &potential, mfem::Vector &reduced, std::unique_ptr<mfem::SparseMatrix> *matrix)
   {
      mfem::Vector full;
      AssembleUntied(potential, full, matrix);
      spread_->MultTranspose(full, reduced);
   }

   // The same before the tied nodes are joined, so that each side of a tied edge still shows its own share.
   void AssembleUntied(const mfem::Vector &potential, mfem::Vector &full, std::unique_ptr<mfem::SparseMatrix> *matrix)
   {
      full.SetSize(space_.GetVSize());
      full.Set(-1.0, sheet_load_);
      mfem::SparseMatrix stiffness(space_.GetVSize());
      mfem::DenseMatrix block(nodes_per_element);
      mfem::Array<int> dofs(nodes_per_element);
      for (int e = 0; e < mesh_.GetNE(); e++)
      {
         const ElementData &element = elements_data_[static_cast<std::size_t>(e)];
         const Material &material = MaterialOf(e);
         const double current = CurrentDensity(e);
         block = 0.0;
         for (const FixedPoint &point : element.points)
         {
            const auto b = FluxDensity(element, point, potential);
            const auto h = materials::Strength(material, b, point.easy, point.state);
            for (std::size_t i = 0; i < nodes_per_element; i++)
            {
               full(element.dofs[i]) += point.weight * (h[0] * point.curl[i][0] + h[1] * point.curl[i][1] - current * point.shape[i]);
            }
            if (!matrix) { continue; }
            const auto d = materials::StrengthDerivative(material, b, point.easy, point.state);
            for (std::size_t j = 0; j < nodes_per_element; j++)
            {
               const double dx = point.weight * (d[0][0] * point.curl[j][0] + d[0][1] * point.curl[j][1]);
               const double dy = point.weight * (d[1][0] * point.curl[j][0] + d[1][1] * point.curl[j][1]);
               for (std::size_t i = 0; i < nodes_per_element; i++)
               {
                  block(static_cast<int>(i), static_cast<int>(j)) += dx * point.curl[i][0] + dy * point.curl[i][1];
               }
            }
         }
         if (matrix)
         {
            std::copy(element.dofs.begin(), element.dofs.end(), dofs.begin());
            stiffness.AddSubMatrix(dofs, dofs, block);
         }
      }
      if (matrix)
      {
         stiffness.Finalize();
         matrix->reset(mfem::RAP(*spread_, stiffness, *spread_));
      }
   }

   // The size against which the residual is judged: the push of currents, magnets and fixed edges on a field-free motor.
   double ReferenceLoad()
   {
      mfem::Vector start(potential_), load(free_count_);
      for (int i = 0; i < start.Size(); i++) { if (spread_->RowSize(i) > 0) { start(i) = 0.0; } }
      Assemble(start, load, nullptr);
      const double size = load.Norml2();
      return size > 0.0 ? size : 1.0;
   }

   // The stored energy is convex, so along a Newton step its slope only rises. Shorten the step while it overshoots.
   void TakeStep(const mfem::Vector &step, mfem::Vector &trial, mfem::Vector &residual, std::unique_ptr<mfem::SparseMatrix> &matrix)
   {
      const double start = residual * step;
      mfem::Vector change(potential_.Size());
      spread_->Mult(step, change);
      double length = 1.0;
      for (int halving = 0; halving < 30; halving++)
      {
         add(potential_, length, change, trial);
         Assemble(trial, residual, nullptr);
         if (residual * step <= 0.5 * std::abs(start)) { break; }
         length *= 0.5;
      }
      Assemble(trial, residual, &matrix);
      potential_ = trial;
   }

   void ReportWork()
   {
      std::map<int, std::array<double, 5>> work;
      ForEachPoint([&](const PointData &point)
      {
         const auto h = materials::Strength(MaterialOf(point.element), point.b, point.easy, point.state);
         const double hb = h[0] * point.b[0] + h[1] * point.b[1];
         auto &sums = work[mesh_.GetAttribute(point.element)];
         sums[0] += point.weight * hb;
         sums[1] += point.weight * std::abs(hb);
         sums[2] += point.weight * CurrentDensity(point.element) * point.potential;
         sums[3] += point.weight * StoredEnergy(point);
         const double outward = point.x * point.b[0] + point.y * point.b[1], around = point.x * point.b[1] - point.y * point.b[0];
         sums[4] += point.weight * outward * around / std::hypot(point.x, point.y) / materials::mu0;
      });
      for (const auto &[region, sums] : work)
      {
         std::cout << "work " << region;
         for (double sum : sums) { std::cout << ' ' << sum; }
         std::cout << '\n';
      }
   }

   // Integral of H dB from zero field to B, along a straight path.
   double StoredEnergy(const PointData &point) const
   {
      const Material &material = MaterialOf(point.element);
      const mfem::IntegrationRule &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 31);
      double energy = 0.0;
      for (int q = 0; q < rule.GetNPoints(); q++)
      {
         const double share = rule.IntPoint(q).x;
         const auto h = materials::Strength(material, std::array<double, 2>{share * point.b[0], share * point.b[1]}, point.easy, point.state);
         energy += rule.IntPoint(q).weight * (h[0] * point.b[0] + h[1] * point.b[1]);
      }
      return energy;
   }

   // Load of one ampere in a winding. Its product with a potential is the winding's flux linkage.
   mfem::Vector WindingLoad(std::size_t winding) const
   {
      mfem::Vector load(space_.GetVSize());
      load = 0.0;
      for (int e = 0; e < mesh_.GetNE(); e++)
      {
         const double density = region_of_[static_cast<std::size_t>(e)]->windings[winding];
         if (density == 0.0) { continue; }
         const ElementData &element = elements_data_[static_cast<std::size_t>(e)];
         for (const FixedPoint &point : element.points)
         {
            for (std::size_t i = 0; i < nodes_per_element; i++) { load(element.dofs[i]) += point.weight * density * point.shape[i]; }
         }
      }
      return load;
   }

   void ReportWindings()
   {
      for (std::size_t k = 0; k < case_.windings; k++) { std::cout << "linkage " << WindingLoad(k) * potential_ << '\n'; }
   }

   // The change of the field per ampere, from the same derivative matrix that Newton's method uses.
   void ReportResponses()
   {
      mfem::Vector residual(free_count_), reduced(free_count_), answer(free_count_), change(space_.GetVSize());
      std::unique_ptr<mfem::SparseMatrix> matrix;
      Assemble(potential_, residual, &matrix);
      mfem::UMFPackSolver direct;
      direct.SetOperator(*matrix);
      for (std::size_t k = 0; k < case_.windings; k++)
      {
         spread_->MultTranspose(WindingLoad(k), reduced);
         direct.Mult(reduced, answer);
         spread_->Mult(answer, change);
         std::cout << "incremental";
         for (std::size_t j = 0; j < case_.windings; j++) { std::cout << ' ' << WindingLoad(j) * change; }
         std::cout << '\n';
         ReportPoints("response", change);
      }
   }

   // Potential and tangential field at the nodes on both sides of each sliding edge. Torque passes through here.
   void ReportSlidingEdges()
   {
      mfem::Vector full;
      for (const TiedEdges &edges : case_.tied)
      {
         if (edges.period == 0.0) { continue; }
         if (full.Size() == 0) { AssembleUntied(potential_, full, nullptr); }
         for (int boundary : {edges.follower, edges.leader})
         {
            for (const EdgeNode &node : NodesOn(boundary))
            {
               std::cout << "gap " << boundary << ' ' << std::atan2(node.y, node.x) << ' ' << potential_(node.dof) << ' ' << full(node.dof) << '\n';
            }
         }
      }
   }

   void ReportMagnets()
   {
      ForEachPoint([&](const PointData &point)
      {
         if (!IsMagnet(point.element)) { return; }
         const auto &magnet = std::get<materials::Magnet>(MaterialOf(point.element));
         const auto h = materials::Strength(MaterialOf(point.element), point.b, point.easy, point.state);
         std::cout << "magnet " << mesh_.GetAttribute(point.element) << ' ' << point.x << ' ' << point.y << ' ' << point.weight << ' '
                   << h[0] * point.easy[0] + h[1] * point.easy[1] << ' ' << point.b[0] * point.easy[0] + point.b[1] * point.easy[1]
                   << ' ' << magnet.RemanenceLeft(point.state.worst) << '\n';
      });
   }

   void LocatePoints()
   {
      const int count = static_cast<int>(case_.points.size());
      if (count == 0) { return; }
      mfem::DenseMatrix where(2, count);
      for (int i = 0; i < count; i++)
      {
         where(0, i) = case_.points[static_cast<std::size_t>(i)][0];
         where(1, i) = case_.points[static_cast<std::size_t>(i)][1];
      }
      if (mesh_.FindPoints(where, probe_elements_, probe_places_, false) != count) { throw std::runtime_error("a probe point lies outside the mesh"); }
   }

   void ReportPoints(const char *word, const mfem::Vector &potential)
   {
      mfem::Array<int> dofs;
      mfem::Vector values, shape;
      for (int i = 0; i < probe_elements_.Size(); i++)
      {
         const int e = probe_elements_[i];
         const auto &[x, y] = case_.points[static_cast<std::size_t>(i)];
         ElementValues(e, potential, dofs, values);
         mfem::ElementTransformation &element = *mesh_.GetElementTransformation(e);
         ElementField field(*space_.GetFE(e), element);
         field.At(probe_places_[i]);
         shape.SetSize(values.Size());
         space_.GetFE(e)->CalcShape(probe_places_[i], shape);
         const auto b = field.FluxDensity(values);
         const auto h = materials::Strength(MaterialOf(e), b, EasyDirection(e, x, y), elements_data_[static_cast<std::size_t>(e)].points.front().state);
         std::cout << word << ' ' << shape * values << ' ' << b[0] << ' ' << b[1] << ' ' << h[0] << ' ' << h[1] << '\n';
      }
   }

   // Net flux through the outline of a patch of elements, read from the elements just outside it.
   void ReportLoops()
   {
      mfem::Vector centre(2), normal(2), values;
      mfem::Array<int> dofs;
      for (const FluxLoop &loop : case_.loops)
      {
         std::vector<bool> inside;
         for (int e = 0; e < mesh_.GetNE(); e++)
         {
            mesh_.GetElementCenter(e, centre);
            inside.push_back(std::hypot(centre(0) - loop.x, centre(1) - loop.y) < loop.radius);
         }
         double net = 0.0, total = 0.0;
         for (int f = 0; f < mesh_.GetNumFaces(); f++)
         {
            int first, second;
            mesh_.GetFaceElements(f, &first, &second);
            const bool first_in = inside[static_cast<std::size_t>(first)];
            const bool second_in = second >= 0 && inside[static_cast<std::size_t>(second)];
            if (first_in == second_in) { continue; }
            mfem::FaceElementTransformations &face = *mesh_.GetFaceElementTransformations(f);
            const bool use_first = second < 0 || second_in;
            const int e = use_first ? first : second;
            ElementValues(e, potential_, dofs, values);
            ElementField field(*space_.GetFE(e), use_first ? *face.Elem1 : *face.Elem2);
            const mfem::IntegrationRule &rule = mfem::IntRules.Get(mfem::Geometry::SEGMENT, 6);
            double flux = 0.0;
            for (int q = 0; q < rule.GetNPoints(); q++)
            {
               face.SetAllIntPoints(&rule.IntPoint(q));
               field.At(use_first ? face.GetElement1IntPoint() : face.GetElement2IntPoint());
               mfem::CalcOrtho(face.Jacobian(), normal);
               const auto b = field.FluxDensity(values);
               flux += rule.IntPoint(q).weight * (b[0] * normal(0) + b[1] * normal(1));
            }
            net += first_in ? flux : -flux;
            total += std::abs(flux);
         }
         std::cout << "loop " << net << ' ' << total << '\n';
      }
   }

   const Case &case_;
   mfem::Mesh mesh_;
   mfem::H1_FECollection elements_;
   mfem::FiniteElementSpace space_;
   mfem::Vector potential_;
   std::vector<const Region *> region_of_;
   std::vector<ElementData> elements_data_;
   std::unique_ptr<mfem::SparseMatrix> spread_; // free unknowns to all unknowns
   int free_count_ = 0;
   Step now_{1.0, 0.0, {}};
   mfem::Vector sheet_load_;
   mfem::Array<int> probe_elements_;
   mfem::Array<mfem::IntegrationPoint> probe_places_;
};

void ReportTangents(const Case &problem)
{
   for (const auto &b : problem.tangents)
   {
      const auto automatic = materials::StrengthDerivative(problem.materials.at(0), b, {1.0, 0.0}, State{});
      const auto by_hand = materials::SteelDerivativeByHand(problem.materials.at(0), b);
      for (const auto &d : {automatic, by_hand})
      {
         std::cout << "tangent " << d[0][0] << ' ' << d[0][1] << ' ' << d[1][0] << ' ' << d[1][1] << '\n';
      }
   }
}

void Run(const Case &problem)
{
   ReportTangents(problem);
   if (problem.mesh.empty()) { return; }
   FieldProblem field(problem);
   if (problem.steps.empty()) { field.ReportAreas(); }
   for (std::size_t i = 0; i < problem.steps.size(); i++)
   {
      const auto outcome = field.Solve(problem.steps[i]);
      field.RememberWorstField();
      std::cout << "step " << i << ' ' << outcome.converged;
      for (double size : outcome.residuals) { std::cout << ' ' << size; }
      std::cout << '\n';
      field.Report();
   }
}
} // namespace

int main()
{
   try
   {
      std::cout.precision(17);
      Run(ReadCase(std::cin));
   }
   catch (const std::exception &error)
   {
      std::cerr << error.what() << '\n';
      return 1;
   }
   return 0;
}
