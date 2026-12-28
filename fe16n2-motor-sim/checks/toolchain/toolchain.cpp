#include <mfem.hpp>

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace
{
constexpr double pi = 3.14159265358979323846;

void Report(const std::string &metric, double value)
{
   std::cout.precision(12);
   std::cout << "METRIC " << metric << ' ' << value << '\n';
}

void ReportVersion()
{
   const std::string build = mfem::GetGitStr();
   std::cout << "TEXT mfem_version " << mfem::GetVersionMajor() << '.'
             << mfem::GetVersionMinor() << '.' << mfem::GetVersionPatch() << '\n'
             << "TEXT mfem_commit " << build.substr(build.rfind("-g") + 2) << '\n';
}

double ExactPotential(const mfem::Vector &x)
{
   return std::sin(pi * x[0]) * std::sin(pi * x[1]);
}

struct FieldSolution
{
   double l2_error;
   double relative_residual;
};

FieldSolution SolveManufacturedField(int cells, int order, double source_scale)
{
   mfem::Mesh mesh = mfem::Mesh::MakeCartesian2D(cells, cells, mfem::Element::TRIANGLE);
   mfem::H1_FECollection elements(order, 2);
   mfem::FiniteElementSpace space(&mesh, &elements);
   mfem::Array<int> boundary(mesh.bdr_attributes.Max());
   boundary = 1;
   mfem::Array<int> fixed_dofs;
   space.GetEssentialTrueDofs(boundary, fixed_dofs);

   mfem::FunctionCoefficient source([source_scale](const mfem::Vector &x)
   { return source_scale * 2.0 * pi * pi * ExactPotential(x); });
   mfem::LinearForm load(&space);
   load.AddDomainIntegrator(new mfem::DomainLFIntegrator(source, 2, 2));
   load.Assemble();

   mfem::BilinearForm stiffness(&space);
   stiffness.AddDomainIntegrator(new mfem::DiffusionIntegrator);
   stiffness.Assemble();

   mfem::GridFunction potential(&space);
   potential = 0.0;
   mfem::SparseMatrix matrix;
   mfem::Vector unknowns, rhs;
   stiffness.FormLinearSystem(fixed_dofs, potential, load, matrix, unknowns, rhs);
   mfem::UMFPackSolver solver(matrix);
   solver.Mult(rhs, unknowns);

   mfem::Vector residual(rhs.Size());
   matrix.Mult(unknowns, residual);
   residual -= rhs;
   stiffness.RecoverFEMSolution(unknowns, load, potential);

   mfem::FunctionCoefficient exact(ExactPotential);
   return {potential.ComputeL2Error(exact), residual.Norml2() / rhs.Norml2()};
}

void CheckField(const std::string &fault)
{
   const double source_scale = fault == "source_1_percent_high" ? 1.01 : 1.0;
   for (int order : {1, 2})
   {
      const FieldSolution coarse = SolveManufacturedField(16, order, source_scale);
      const FieldSolution fine = SolveManufacturedField(32, order, source_scale);
      const std::string prefix = "order" + std::to_string(order) + "_";
      Report(prefix + "convergence_rate", std::log2(coarse.l2_error / fine.l2_error));
      Report(prefix + "relative_residual", fine.relative_residual);
      if (order == 2) { Report("order2_l2_error", fine.l2_error); }
   }
}

double RegionArea(mfem::Mesh &mesh, const std::string &region)
{
   if (!mesh.attribute_sets.AttributeSetExists(region))
   {
      throw std::runtime_error("mesh has no region named " + region);
   }
   mfem::Array<int> marker = mesh.attribute_sets.GetAttributeSetMarker(region);
   double area = 0.0;
   for (int e = 0; e < mesh.GetNE(); e++)
   {
      if (marker[mesh.GetAttribute(e) - 1]) { area += mesh.GetElementVolume(e); }
   }
   return area;
}

void CheckMeshImport(const std::string &mesh_file)
{
   mfem::Mesh mesh(mesh_file);
   const double magnet = pi * (0.03 * 0.03 - 0.02 * 0.02);
   const double air = pi * (0.04 * 0.04 - 0.03 * 0.03);
   Report("magnet_area_relative_error", std::abs(RegionArea(mesh, "magnet") / magnet - 1.0));
   Report("air_area_relative_error", std::abs(RegionArea(mesh, "air") / air - 1.0));
}
}

int main(int argc, char **argv)
{
   try
   {
      const std::string mode = argc > 1 ? argv[1] : "";
      const std::string argument = argc > 2 ? argv[2] : "";
      if (mode == "version") { ReportVersion(); }
      else if (mode == "field") { CheckField(argument); }
      else if (mode == "mesh") { CheckMeshImport(argument); }
      else { throw std::runtime_error("usage: check_toolchain version | field [fault] | mesh <file>"); }
   }
   catch (const std::exception &error)
   {
      std::cerr << error.what() << '\n';
      return 1;
   }
   return 0;
}
