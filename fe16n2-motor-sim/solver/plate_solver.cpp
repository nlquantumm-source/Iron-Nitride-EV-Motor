// Solves two linear problems on a flat section: stress in a spinning rotor (plane stress) and steady heat.
// Reads one case as plain words on standard input and prints results as lines of words. sim/plate.py writes and reads both.
#include <mfem.hpp>

#include <cmath>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
struct Region
{
   double stiffness = 0.0, poisson = 0.0, density = 0.0; // stress
   double conductivity = 0.0, heat = 0.0;                // heat
};

struct Side
{
   int boundary;
   double angle; // direction of the radial line that the side lies on
};

struct Case
{
   std::string mesh;
   std::map<int, Region> regions;
   std::vector<Side> sliding;
   std::vector<int> cold; // boundaries held at zero temperature
   double speed = 0.0;    // rad/s
};

template <typename T> T Read(std::istream &in, const std::string &what)
{
   T value;
   if (!(in >> value)) { throw std::runtime_error("cannot read " + what); }
   return value;
}

Case ReadCase(std::istream &in)
{
   Case problem;
   for (std::string word; in >> word;)
   {
      const auto number = [&] { return Read<double>(in, word); };
      const auto integer = [&] { return Read<int>(in, word); };
      if (word == "mesh") { problem.mesh = Read<std::string>(in, word); }
      else if (word == "solid")
      {
         Region &region = problem.regions[integer()];
         region.stiffness = number();
         region.poisson = number();
         region.density = number();
      }
      else if (word == "heated")
      {
         Region &region = problem.regions[integer()];
         region.conductivity = number();
         region.heat = number();
      }
      else if (word == "speed") { problem.speed = number(); }
      else if (word == "slide") { const int boundary = integer(); problem.sliding.push_back({boundary, number()}); }
      else if (word == "cold") { problem.cold.push_back(integer()); }
      else { throw std::runtime_error("unknown word " + word); }
   }
   return problem;
}

// One value per mesh region, in the order of the region numbers.
template <typename Pick> mfem::PWConstCoefficient PerRegion(const Case &problem, const mfem::Mesh &mesh, const Pick &pick)
{
   mfem::Vector values(mesh.attributes.Max());
   values = 0.0;
   for (int i = 0; i < mesh.attributes.Size(); i++)
   {
      const int number = mesh.attributes[i];
      const auto found = problem.regions.find(number);
      if (found == problem.regions.end()) { throw std::runtime_error("a mesh region has no material"); }
      values(number - 1) = pick(found->second);
   }
   return mfem::PWConstCoefficient(values);
}

mfem::Array<int> Marker(const mfem::Mesh &mesh, const std::vector<int> &boundaries)
{
   mfem::Array<int> marker(mesh.bdr_attributes.Max());
   marker = 0;
   for (int boundary : boundaries)
   {
      if (boundary > marker.Size()) { throw std::runtime_error("the mesh has no such boundary"); }
      marker[boundary - 1] = 1;
   }
   return marker;
}

void Solve(mfem::BilinearForm &stiffness, mfem::LinearForm &load, mfem::GridFunction &answer, const mfem::Array<int> &fixed)
{
   mfem::SparseMatrix matrix;
   mfem::Vector x, b;
   stiffness.FormLinearSystem(fixed, answer, load, matrix, x, b);
   mfem::UMFPackSolver direct;
   direct.SetOperator(matrix);
   direct.Mult(b, x);
   stiffness.RecoverFEMSolution(x, load, answer);
}

// Stress at a point, scaled for plane stress: xx, yy, xy.
std::array<double, 3> Stress(const Region &region, const mfem::DenseMatrix &slope)
{
   const double e = region.stiffness, nu = region.poisson, plate = e / (1.0 - nu * nu);
   return {plate * (slope(0, 0) + nu * slope(1, 1)), plate * (slope(1, 1) + nu * slope(0, 0)), e / (2.0 * (1.0 + nu)) * (slope(0, 1) + slope(1, 0))};
}

// The stress jumps a little from element to element. At every corner the elements of one region are averaged.
void ReportStress(const Case &problem, mfem::Mesh &mesh, const mfem::GridFunction &move)
{
   struct Sum { std::array<double, 3> stress{0.0, 0.0, 0.0}; int count = 0; };
   std::map<std::pair<int, int>, Sum> corners;
   std::map<int, std::array<double, 3>> places;
   mfem::Array<int> vertices;
   mfem::DenseMatrix slope;
   mfem::Vector x(2);
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      mesh.GetElementVertices(e, vertices);
      mfem::ElementTransformation &element = *mesh.GetElementTransformation(e);
      const mfem::IntegrationRule &ends = *mfem::Geometries.GetVertices(mesh.GetElementBaseGeometry(e));
      for (int k = 0; k < vertices.Size(); k++)
      {
         element.SetIntPoint(&ends.IntPoint(k));
         move.GetVectorGradient(element, slope);
         element.Transform(ends.IntPoint(k), x);
         const auto stress = Stress(problem.regions.at(mesh.GetAttribute(e)), slope);
         Sum &sum = corners[{mesh.GetAttribute(e), vertices[k]}];
         for (std::size_t i = 0; i < 3; i++) { sum.stress[i] += stress[i]; }
         sum.count++;
         places[vertices[k]] = {x(0), x(1), 0.0};
      }
   }
   for (const auto &[key, sum] : corners)
   {
      const double xx = sum.stress[0] / sum.count, yy = sum.stress[1] / sum.count, xy = sum.stress[2] / sum.count;
      std::cout << "stress " << key.first << ' ' << places[key.second][0] << ' ' << places[key.second][1] << ' '
                << std::sqrt(xx * xx - xx * yy + yy * yy + 3.0 * xy * xy) << '\n';
   }
}

void SolveStress(const Case &problem, mfem::Mesh &mesh)
{
   const mfem::H1_FECollection elements(2, 2);
   mfem::FiniteElementSpace space(&mesh, &elements, 2);
   // Plane stress is plane strain with a changed first constant.
   auto lambda = PerRegion(problem, mesh, [](const Region &r) { return r.stiffness * r.poisson / (1.0 - r.poisson * r.poisson); });
   auto mu = PerRegion(problem, mesh, [](const Region &r) { return r.stiffness / (2.0 * (1.0 + r.poisson)); });
   auto density = PerRegion(problem, mesh, [](const Region &r) { return r.density; });
   const double turn = problem.speed * problem.speed;
   mfem::VectorFunctionCoefficient outward(2, [turn](const mfem::Vector &x, mfem::Vector &f) { f(0) = turn * x(0); f(1) = turn * x(1); });
   mfem::ScalarVectorProductCoefficient pull(density, outward);

   mfem::BilinearForm stiffness(&space);
   stiffness.AddDomainIntegrator(new mfem::ElasticityIntegrator(lambda, mu));
   double largest = 0.0;
   for (const auto &[number, region] : problem.regions) { largest = std::max(largest, region.stiffness); }
   // Without sides nothing holds the part in place. Springs a billion times softer than the part keep it from drifting.
   mfem::ConstantCoefficient spring(1e-9 * largest / 1e-4);
   if (problem.sliding.empty()) { stiffness.AddDomainIntegrator(new mfem::VectorMassIntegrator(spring)); }
   // A sliding side may move along itself only: very stiff springs act across it.
   const double hold = 1e6 * largest;
   std::vector<mfem::Array<int>> markers;
   std::vector<mfem::MatrixConstantCoefficient> across;
   std::vector<mfem::Vector> normals;
   for (const Side &side : problem.sliding)
   {
      mfem::Vector n(2);
      n(0) = -std::sin(side.angle);
      n(1) = std::cos(side.angle);
      mfem::DenseMatrix both(2);
      mfem::MultVVt(n, both);
      both *= hold;
      normals.push_back(n);
      markers.push_back(Marker(mesh, {side.boundary}));
      across.emplace_back(both);
   }
   for (std::size_t k = 0; k < across.size(); k++) { stiffness.AddBoundaryIntegrator(new mfem::VectorMassIntegrator(across[k]), markers[k]); }
   stiffness.Assemble();
   mfem::LinearForm load(&space);
   load.AddDomainIntegrator(new mfem::VectorDomainLFIntegrator(pull));
   load.Assemble();
   mfem::GridFunction move(&space);
   move = 0.0;
   Solve(stiffness, load, move, mfem::Array<int>());

   for (std::size_t k = 0; k < across.size(); k++)
   {
      double force = 0.0;
      mfem::Vector u(2);
      for (int b = 0; b < mesh.GetNBE(); b++)
      {
         if (mesh.GetBdrAttribute(b) != problem.sliding[k].boundary) { continue; }
         mfem::ElementTransformation &edge = *mesh.GetBdrElementTransformation(b);
         const mfem::IntegrationRule &rule = mfem::IntRules.Get(edge.GetGeometryType(), 6);
         for (int q = 0; q < rule.GetNPoints(); q++)
         {
            edge.SetIntPoint(&rule.IntPoint(q));
            move.GetVectorValue(edge, rule.IntPoint(q), u);
            force += rule.IntPoint(q).weight * edge.Weight() * hold * (u * normals[k]);
         }
      }
      std::cout << "side " << problem.sliding[k].boundary << ' ' << force << '\n';
   }
   double farthest = 0.0;
   for (int i = 0; i < space.GetNDofs(); i++) { farthest = std::max(farthest, std::hypot(move(space.DofToVDof(i, 0)), move(space.DofToVDof(i, 1)))); }
   std::cout << "moved " << farthest << '\n';
   ReportStress(problem, mesh, move);
}

void SolveHeat(const Case &problem, mfem::Mesh &mesh)
{
   const mfem::H1_FECollection elements(2, 2);
   mfem::FiniteElementSpace space(&mesh, &elements);
   auto conductivity = PerRegion(problem, mesh, [](const Region &r) { return r.conductivity; });
   auto heat = PerRegion(problem, mesh, [](const Region &r) { return r.heat; });
   mfem::BilinearForm stiffness(&space);
   stiffness.AddDomainIntegrator(new mfem::DiffusionIntegrator(conductivity));
   stiffness.Assemble();
   mfem::LinearForm load(&space);
   load.AddDomainIntegrator(new mfem::DomainLFIntegrator(heat));
   load.Assemble();
   mfem::GridFunction rise(&space);
   rise = 0.0;
   mfem::Array<int> fixed, marker = Marker(mesh, problem.cold);
   space.GetEssentialTrueDofs(marker, fixed);
   if (fixed.Size() == 0) { throw std::runtime_error("nothing carries the heat away"); }
   Solve(stiffness, load, rise, fixed);
   std::cout << "hottest " << rise.Max() << '\n';
}

void Run(const Case &problem)
{
   mfem::Mesh mesh(problem.mesh, 1, 0, false);
   if (mesh.CheckElementOrientation(false) > 0) { throw std::runtime_error("the mesh has clockwise triangles"); }
   if (problem.regions.empty()) { throw std::runtime_error("no region has a material"); }
   if (problem.regions.begin()->second.stiffness > 0.0) { SolveStress(problem, mesh); }
   else { SolveHeat(problem, mesh); }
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
