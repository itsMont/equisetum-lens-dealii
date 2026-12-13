/* ---------------------------------------------------------------------
 *  Equisetum LENS project -- STEP 1: linear swelling of the outer layer
 *
 *  Question answered by this step
 *  ------------------------------
 *  "If the outer (porous) layer of an elater is suddenly exposed to a new
 *   humidity, how fast does the new water content diffuse through its
 *   thickness?"  -- in the simplest (linearised) setting, where the
 *   poroelastic diffusivity D is constant.
 *
 *  Non-dimensional problem (see README.md for the derivation):
 *
 *     dPhi/dT = D d^2 Phi/dZ^2            0 < Z < 1,  T > 0
 *     dPhi/dZ = 0           at Z = 0     (inner layer is impermeable)
 *     Phi     = Phi_1       at Z = 1     (surface in equilibrium with air)
 *     Phi     = Phi_star    at T = 0     (uniform initial state)
 *
 *  which has the exact Fourier-series solution implemented below. In 2d
 *  we solve the same problem on a slab [0,W]x[0,1] (only the top face
 *  exposed), which is still 1d physics but nicer to look at in ParaView.
 *
 *  deal.II tutorials used
 *  ----------------------
 *   step-3/step-4 : FE basics, dimension-independent programming
 *   step-7        : error norms with VectorTools::integrate_difference,
 *                   ConvergenceTable
 *   step-26       : theta-scheme with mass and Laplace matrices
 *
 *  Modifications w.r.t. step-26
 *  ----------------------------
 *   * no source term, Dirichlet on one face only, homogeneous Neumann
 *     elsewhere (the impermeable inner layer);
 *   * an exact solution is available, so we measure errors;
 *   * "Rannacher start-up": the first few steps of Crank-Nicolson are
 *     replaced by implicit Euler to damp the non-smooth initial data;
 *   * three run modes: a single run with ParaView output, a spatial
 *     convergence study and a temporal convergence study.
 * --------------------------------------------------------------------- */

#include <deal.II/base/convergence_table.h>
#include <deal.II/base/function.h>
#include <deal.II/base/parameter_handler.h>
#include <deal.II/base/quadrature_lib.h>
#include <deal.II/base/utilities.h>

#include <deal.II/dofs/dof_handler.h>
#include <deal.II/dofs/dof_tools.h>

#include <deal.II/fe/fe_q.h>
#include <deal.II/fe/fe_values.h>

#include <deal.II/grid/grid_generator.h>
#include <deal.II/grid/tria.h>

#include <deal.II/lac/affine_constraints.h>
#include <deal.II/lac/dynamic_sparsity_pattern.h>
#include <deal.II/lac/precondition.h>
#include <deal.II/lac/solver_cg.h>
#include <deal.II/lac/sparse_matrix.h>
#include <deal.II/lac/vector.h>

#include <deal.II/numerics/data_out.h>
#include <deal.II/numerics/matrix_creator.h>
#include <deal.II/numerics/matrix_tools.h>
#include <deal.II/numerics/vector_tools.h>

#include <cmath>
#include <fstream>
#include <iostream>

#include "output_tools.h"

namespace Step01
{
  using namespace dealii;
  using namespace Equisetum;

  // ===================================================================
  //  Parameters (read from a .prm file, see params/)
  // ===================================================================
  struct Parameters
  {
    // Mesh / FE
    unsigned int dimension        = 1;
    unsigned int refinement_level = 6;
    unsigned int fe_degree        = 1;
    double       slab_width       = 3.0; // only used in 2d

    // Time stepping
    double       theta           = 0.5;
    double       time_step       = 1e-3;
    double       end_time        = 0.5;
    unsigned int rannacher_steps = 2;

    // Physics (non-dimensional)
    double Phi_star    = 1.4; // initial uniform state
    double Phi_surface = 1.1; // surface value (after a humidity jump)
    double D           = 1.0; // diffusivity (=1 when time is scaled by tau)

    // Run control
    std::string  mode             = "run";
    std::string  output_directory = "results/step-01";
    unsigned int output_every     = 10;
    unsigned int n_profile_points = 101;
    std::string  profile_times    = "0.001, 0.01, 0.05, 0.1, 0.2, 0.5";

    // Convergence studies
    unsigned int min_level           = 3;
    unsigned int max_level           = 9;
    double       space_study_dt      = 1e-4;
    unsigned int time_study_level    = 10;
    double       time_study_dt_max   = 0.1;
    unsigned int time_study_n_halvings = 7;

    static void declare(ParameterHandler &prm)
    {
      prm.enter_subsection("Mesh");
      prm.declare_entry("dimension", "1", Patterns::Integer(1, 2));
      prm.declare_entry("refinement level", "6", Patterns::Integer(0, 16),
                        "Number of global refinements of the unit interval "
                        "(2^level cells across the thickness)");
      prm.declare_entry("fe degree", "1", Patterns::Integer(1, 4));
      prm.declare_entry("slab width", "3.0", Patterns::Double(0.0),
                        "Width of the 2d slab, in units of the thickness");
      prm.leave_subsection();

      prm.enter_subsection("Time");
      prm.declare_entry("theta", "0.5", Patterns::Double(0.0, 1.0),
                        "0 = explicit Euler, 0.5 = Crank-Nicolson, 1 = implicit Euler");
      prm.declare_entry("time step", "1e-3", Patterns::Double(0.0));
      prm.declare_entry("end time", "0.5", Patterns::Double(0.0));
      prm.declare_entry("rannacher steps", "2", Patterns::Integer(0),
                        "Number of initial implicit-Euler steps when theta<1");
      prm.leave_subsection();

      prm.enter_subsection("Physics");
      prm.declare_entry("Phi initial", "1.4", Patterns::Double(0.0),
                        "Phi* = phi/phi_0 of the uniform initial state");
      prm.declare_entry("Phi surface", "1.1", Patterns::Double(0.0),
                        "Phi_1 imposed on the exposed surface for T>0");
      prm.declare_entry("D", "1.0", Patterns::Double(0.0));
      prm.leave_subsection();

      prm.enter_subsection("Output");
      prm.declare_entry("mode", "run",
                        Patterns::Selection("run|convergence-space|convergence-time"));
      prm.declare_entry("directory", "results/step-01", Patterns::Anything());
      prm.declare_entry("output every", "10", Patterns::Integer(1));
      prm.declare_entry("profile points", "101", Patterns::Integer(2));
      prm.declare_entry("profile times", "0.001, 0.01, 0.05, 0.1, 0.2, 0.5",
                        Patterns::List(Patterns::Double(0.0)));
      prm.leave_subsection();

      prm.enter_subsection("Convergence");
      prm.declare_entry("min level", "3", Patterns::Integer(0));
      prm.declare_entry("max level", "9", Patterns::Integer(0));
      prm.declare_entry("space study time step", "1e-4", Patterns::Double(0.0));
      prm.declare_entry("time study level", "10", Patterns::Integer(0));
      prm.declare_entry("time study largest dt", "0.1", Patterns::Double(0.0));
      prm.declare_entry("time study halvings", "7", Patterns::Integer(1));
      prm.leave_subsection();
    }

    void parse(ParameterHandler &prm)
    {
      prm.enter_subsection("Mesh");
      dimension        = prm.get_integer("dimension");
      refinement_level = prm.get_integer("refinement level");
      fe_degree        = prm.get_integer("fe degree");
      slab_width       = prm.get_double("slab width");
      prm.leave_subsection();

      prm.enter_subsection("Time");
      theta           = prm.get_double("theta");
      time_step       = prm.get_double("time step");
      end_time        = prm.get_double("end time");
      rannacher_steps = prm.get_integer("rannacher steps");
      prm.leave_subsection();

      prm.enter_subsection("Physics");
      Phi_star    = prm.get_double("Phi initial");
      Phi_surface = prm.get_double("Phi surface");
      D           = prm.get_double("D");
      prm.leave_subsection();

      prm.enter_subsection("Output");
      mode             = prm.get("mode");
      output_directory = prm.get("directory");
      output_every     = prm.get_integer("output every");
      n_profile_points = prm.get_integer("profile points");
      profile_times    = prm.get("profile times");
      prm.leave_subsection();

      prm.enter_subsection("Convergence");
      min_level             = prm.get_integer("min level");
      max_level             = prm.get_integer("max level");
      space_study_dt        = prm.get_double("space study time step");
      time_study_level      = prm.get_integer("time study level");
      time_study_dt_max     = prm.get_double("time study largest dt");
      time_study_n_halvings = prm.get_integer("time study halvings");
      prm.leave_subsection();
    }
  };


  // ===================================================================
  //  Exact solution (separation of variables / Fourier cosine series)
  //
  //   Phi(Z,T) = Phi_1 + (Phi* - Phi_1) * sum_k  4(-1)^k / ((2k+1) pi)
  //              * cos((2k+1) pi Z / 2) * exp(-((2k+1) pi / 2)^2 D T)
  //
  //  Each term is one "mode" of the layer; mode k decays on the time
  //  scale 4 / ((2k+1)^2 pi^2 D), so fine-scale features vanish first.
  // ===================================================================
  template <int dim>
  class ExactSolution : public Function<dim>
  {
  public:
    ExactSolution(const double Phi_star, const double Phi_1, const double D)
      : Function<dim>(1)
      , Phi_star(Phi_star)
      , Phi_1(Phi_1)
      , D(D)
    {}

    virtual double value(const Point<dim> &p, const unsigned int = 0) const override
    {
      const double Z = p[dim - 1];
      const double T = this->get_time();
      if (T <= 0.0)
        return (Z < 1.0 - 1e-14) ? Phi_star : Phi_1;
      double sum = 0.0;
      for (unsigned int k = 0; k < 200000; ++k)
        {
          const double m     = (2.0 * k + 1.0) * numbers::PI / 2.0;
          const double decay = std::exp(-m * m * D * T);
          if (decay < 1e-18)
            break;
          sum += (k % 2 == 0 ? 1.0 : -1.0) * 2.0 / m * std::cos(m * Z) * decay;
        }
      return Phi_1 + (Phi_star - Phi_1) * sum;
    }

    virtual Tensor<1, dim> gradient(const Point<dim> &p, const unsigned int = 0) const override
    {
      Tensor<1, dim> grad;
      const double   Z = p[dim - 1];
      const double   T = this->get_time();
      if (T <= 0.0)
        return grad;
      double sum = 0.0;
      for (unsigned int k = 0; k < 200000; ++k)
        {
          const double m     = (2.0 * k + 1.0) * numbers::PI / 2.0;
          const double decay = std::exp(-m * m * D * T);
          if (decay < 1e-18)
            break;
          sum += (k % 2 == 0 ? 1.0 : -1.0) * (-2.0) * std::sin(m * Z) * decay;
        }
      grad[dim - 1] = (Phi_star - Phi_1) * sum;
      return grad;
    }

    // Mean value over the thickness, i.e. how much water the layer holds.
    double mean(const double T) const
    {
      double sum = 0.0;
      for (unsigned int k = 0; k < 200000; ++k)
        {
          const double m     = (2.0 * k + 1.0) * numbers::PI / 2.0;
          const double decay = std::exp(-m * m * D * T);
          if (decay < 1e-18 && k > 10)
            break;
          sum += 2.0 / (m * m) * decay;
        }
      return Phi_1 + (Phi_star - Phi_1) * sum;
    }

  private:
    const double Phi_star, Phi_1, D;
  };


  // ===================================================================
  //  The solver class (follows the layout of step-26)
  // ===================================================================
  template <int dim>
  class LinearSwelling
  {
  public:
    LinearSwelling(const Parameters &prm);

    // Runs one simulation; returns {L2 error, H1-seminorm error} at the end.
    std::pair<double, double> run(const unsigned int refinement_level,
                                  const double       time_step,
                                  const double       theta,
                                  const unsigned int rannacher_steps,
                                  const bool         write_output);

    unsigned int n_dofs() const
    {
      return dof_handler.n_dofs();
    }

  private:
    void make_grid(const unsigned int refinement_level);
    void setup_system();
    void solve_time_step();
    void output_results(const double time);
    void write_profiles(const double time);

    const Parameters &prm;

    Triangulation<dim> triangulation;
    const FE_Q<dim>    fe;
    DoFHandler<dim>    dof_handler;

    AffineConstraints<double> constraints;

    SparsityPattern      sparsity_pattern;
    SparseMatrix<double> mass_matrix;
    SparseMatrix<double> laplace_matrix;
    SparseMatrix<double> system_matrix;

    Vector<double> solution;
    Vector<double> old_solution;
    Vector<double> system_rhs;

    types::boundary_id exposed_boundary_id;

    PVDWriter pvd;
    CSVWriter timeseries;
    CSVWriter profiles;
  };


  template <int dim>
  LinearSwelling<dim>::LinearSwelling(const Parameters &prm)
    : prm(prm)
    , fe(prm.fe_degree)
    , dof_handler(triangulation)
    // With colorize=true, subdivided_hyper_rectangle numbers the faces
    // 0,1 (x=min,max), 2,3 (y=min,max), ... The exposed surface Z=1 is
    // therefore the face "upper end of the last coordinate".
    , exposed_boundary_id(2 * dim - 1)
  {}


  template <int dim>
  void LinearSwelling<dim>::make_grid(const unsigned int refinement_level)
  {
    triangulation.clear();
    const unsigned int n_z = 1u << refinement_level;
    std::vector<unsigned int> repetitions(dim, n_z);
    Point<dim>                p1, p2;
    for (unsigned int d = 0; d < dim; ++d)
      p2[d] = 1.0;
    if (dim == 2)
      {
        // Keep the cells square in the slab [0,W]x[0,1]
        p2[0]          = prm.slab_width;
        repetitions[0] = static_cast<unsigned int>(std::round(prm.slab_width * n_z));
      }
    GridGenerator::subdivided_hyper_rectangle(triangulation, repetitions, p1, p2, /*colorize=*/true);
  }


  template <int dim>
  void LinearSwelling<dim>::setup_system()
  {
    dof_handler.distribute_dofs(fe);

    // No hanging nodes in this step (uniform mesh), but we keep the
    // AffineConstraints object to mirror step-26 and step-6.
    constraints.clear();
    DoFTools::make_hanging_node_constraints(dof_handler, constraints);
    constraints.close();

    DynamicSparsityPattern dsp(dof_handler.n_dofs());
    DoFTools::make_sparsity_pattern(dof_handler, dsp, constraints, /*keep_constrained_dofs=*/true);
    sparsity_pattern.copy_from(dsp);

    mass_matrix.reinit(sparsity_pattern);
    laplace_matrix.reinit(sparsity_pattern);
    system_matrix.reinit(sparsity_pattern);

    // M_ij = int phi_i phi_j,  A_ij = int grad phi_i . grad phi_j
    MatrixCreator::create_mass_matrix(dof_handler, QGauss<dim>(fe.degree + 1), mass_matrix);
    MatrixCreator::create_laplace_matrix(dof_handler, QGauss<dim>(fe.degree + 1), laplace_matrix);

    solution.reinit(dof_handler.n_dofs());
    old_solution.reinit(dof_handler.n_dofs());
    system_rhs.reinit(dof_handler.n_dofs());
  }


  template <int dim>
  void LinearSwelling<dim>::solve_time_step()
  {
    SolverControl            solver_control(5000, 1e-14 * std::max(1.0, system_rhs.l2_norm()));
    SolverCG<Vector<double>> cg(solver_control);

    PreconditionSSOR<SparseMatrix<double>> preconditioner;
    preconditioner.initialize(system_matrix, 1.0);

    cg.solve(system_matrix, solution, system_rhs, preconditioner);
    constraints.distribute(solution);
  }


  template <int dim>
  void LinearSwelling<dim>::output_results(const double time)
  {
    ExactSolution<dim> exact(prm.Phi_star, prm.Phi_surface, prm.D);
    exact.set_time(time);

    Vector<double> exact_interpolated(dof_handler.n_dofs());
    VectorTools::interpolate(dof_handler, exact, exact_interpolated);
    Vector<double> error = solution;
    error -= exact_interpolated;

    DataOut<dim> data_out;
    data_out.attach_dof_handler(dof_handler);
    data_out.add_data_vector(solution, "Phi");
    data_out.add_data_vector(exact_interpolated, "Phi_exact");
    data_out.add_data_vector(error, "error");
    data_out.build_patches(fe.degree);

    DataOutBase::VtkFlags flags;
    flags.time = time;
    data_out.set_flags(flags);

    const std::string filename = pvd.next_filename(time);
    std::ofstream     out(pvd.full_path(filename));
    data_out.write_vtu(out);
  }


  // Sample Phi along the thickness (at the centre of the slab in 2d) and
  // store it with the exact solution, for line plots of the profiles.
  template <int dim>
  void LinearSwelling<dim>::write_profiles(const double time)
  {
    ExactSolution<dim> exact(prm.Phi_star, prm.Phi_surface, prm.D);
    exact.set_time(time);
    for (unsigned int i = 0; i < prm.n_profile_points; ++i)
      {
        Point<dim> p;
        if (dim == 2)
          p[0] = 0.5 * prm.slab_width;
        p[dim - 1]        = static_cast<double>(i) / (prm.n_profile_points - 1);
        const double phih = VectorTools::point_value(dof_handler, solution, p);
        profiles.row({time, p[dim - 1], phih, exact.value(p)});
      }
  }


  template <int dim>
  std::pair<double, double> LinearSwelling<dim>::run(const unsigned int refinement_level,
                                                     const double       time_step,
                                                     const double       theta,
                                                     const unsigned int rannacher_steps,
                                                     const bool         write_output)
  {
    make_grid(refinement_level);
    setup_system();

    // Initial condition: uniform Phi*. (At the exposed surface node this
    // is inconsistent with the boundary value Phi_1 imposed from the
    // first step on: this jump is what makes Crank-Nicolson misbehave.)
    VectorTools::interpolate(dof_handler, Functions::ConstantFunction<dim>(prm.Phi_star), old_solution);
    solution = old_solution;

    std::vector<double> profile_times =
      Utilities::string_to_double(Utilities::split_string_list(prm.profile_times));
    unsigned int next_profile = 0;

    if (write_output)
      {
        ensure_directory(prm.output_directory);
        pvd.reset(prm.output_directory, "solution-" + std::to_string(dim) + "d");
        timeseries.open(prm.output_directory + "/timeseries-" + std::to_string(dim) + "d.csv",
                        {"time", "L2_error", "mean_Phi", "mean_Phi_exact"});
        profiles.open(prm.output_directory + "/profiles-" + std::to_string(dim) + "d.csv",
                      {"time", "Z", "Phi", "Phi_exact"});
        output_results(0.0);
        std::cout << "   Number of active cells: " << triangulation.n_active_cells()
                  << ", degrees of freedom: " << dof_handler.n_dofs() << std::endl;
      }

    ExactSolution<dim> exact(prm.Phi_star, prm.Phi_surface, prm.D);
    Vector<double>     tmp(dof_handler.n_dofs());
    Vector<double>     difference_per_cell(triangulation.n_active_cells());

    const unsigned int n_steps = static_cast<unsigned int>(std::round(prm.end_time / time_step));
    double             time    = 0.0;

    for (unsigned int step = 1; step <= n_steps; ++step)
      {
        time += time_step;
        // Rannacher start-up: implicit Euler for the first few steps.
        const double th = (step <= rannacher_steps) ? 1.0 : theta;

        // ---- right-hand side: (M - (1-th) k D A) U^{n-1}  [step-26] ----
        mass_matrix.vmult(system_rhs, old_solution);
        laplace_matrix.vmult(tmp, old_solution);
        system_rhs.add(-(1.0 - th) * time_step * prm.D, tmp);

        // ---- matrix: M + th k D A -----------------------------------
        system_matrix.copy_from(mass_matrix);
        system_matrix.add(th * time_step * prm.D, laplace_matrix);

        constraints.condense(system_matrix, system_rhs);

        // ---- Dirichlet condition on the exposed surface ---------------
        std::map<types::global_dof_index, double> boundary_values;
        VectorTools::interpolate_boundary_values(dof_handler,
                                                 exposed_boundary_id,
                                                 Functions::ConstantFunction<dim>(prm.Phi_surface),
                                                 boundary_values);
        MatrixTools::apply_boundary_values(boundary_values, system_matrix, solution, system_rhs);

        solve_time_step();

        if (write_output)
          {
            exact.set_time(time);
            VectorTools::integrate_difference(dof_handler, solution, exact, difference_per_cell,
                                              QGauss<dim>(fe.degree + 2), VectorTools::L2_norm);
            const double L2 = VectorTools::compute_global_error(triangulation, difference_per_cell,
                                                                VectorTools::L2_norm);
            // mean of Phi over the domain (divide by the domain volume)
            const double volume = (dim == 2 ? prm.slab_width : 1.0);
            const double mean   = VectorTools::compute_mean_value(dof_handler, QGauss<dim>(fe.degree + 1),
                                                                solution, 0);
            timeseries.row({time, L2 / std::sqrt(volume), mean, exact.mean(time)});

            if (step % prm.output_every == 0 || step == n_steps)
              output_results(time);
            while (next_profile < profile_times.size() &&
                   time >= profile_times[next_profile] - 0.5 * time_step)
              {
                write_profiles(time);
                ++next_profile;
              }
          }

        old_solution = solution;
      }

    // ---- final errors (step-7 style) ---------------------------------
    exact.set_time(time);
    VectorTools::integrate_difference(dof_handler, solution, exact, difference_per_cell,
                                      QGauss<dim>(fe.degree + 2), VectorTools::L2_norm);
    const double L2 =
      VectorTools::compute_global_error(triangulation, difference_per_cell, VectorTools::L2_norm);
    VectorTools::integrate_difference(dof_handler, solution, exact, difference_per_cell,
                                      QGauss<dim>(fe.degree + 2), VectorTools::H1_seminorm);
    const double H1 =
      VectorTools::compute_global_error(triangulation, difference_per_cell, VectorTools::H1_seminorm);
    return {L2, H1};
  }


  // ===================================================================
  //  Drivers for the three modes
  // ===================================================================
  template <int dim>
  void run_single(const Parameters &prm)
  {
    std::cout << "Single run in " << dim << "d, theta = " << prm.theta << ", dt = " << prm.time_step
              << std::endl;
    LinearSwelling<dim> problem(prm);
    const auto          err = problem.run(prm.refinement_level, prm.time_step, prm.theta,
                                          prm.rannacher_steps, true);
    std::cout << "   Final errors: L2 = " << err.first << ", H1-semi = " << err.second << std::endl;
  }


  template <int dim>
  void run_space_convergence(const Parameters &prm)
  {
    ensure_directory(prm.output_directory);
    ConvergenceTable table;
    std::cout << "Spatial convergence study, Q" << prm.fe_degree
              << ", Crank-Nicolson + Rannacher, dt = " << prm.space_study_dt << std::endl;
    for (unsigned int level = prm.min_level; level <= prm.max_level; ++level)
      {
        LinearSwelling<dim> problem(prm);
        const auto err = problem.run(level, prm.space_study_dt, 0.5, prm.rannacher_steps, false);
        table.add_value("level", level);
        table.add_value("h", 1.0 / (1u << level));
        table.add_value("dofs", problem.n_dofs());
        table.add_value("L2", err.first);
        table.add_value("H1", err.second);
        std::cout << "   level " << level << ": L2 = " << err.first << ", H1 = " << err.second << std::endl;
      }
    table.set_scientific("h", true);
    table.set_scientific("L2", true);
    table.set_scientific("H1", true);
    table.evaluate_convergence_rates("L2", ConvergenceTable::reduction_rate_log2);
    table.evaluate_convergence_rates("H1", ConvergenceTable::reduction_rate_log2);
    table.write_text(std::cout);
    std::ofstream out(prm.output_directory + "/convergence-space-Q" + std::to_string(prm.fe_degree) +
                      ".txt");
    table.write_text(out);
  }


  template <int dim>
  void run_time_convergence(const Parameters &prm)
  {
    ensure_directory(prm.output_directory);
    struct Scheme
    {
      std::string  name;
      double       theta;
      unsigned int rannacher;
    };
    const std::vector<Scheme> schemes = {{"implicit-Euler", 1.0, 0},
                                         {"Crank-Nicolson", 0.5, 0},
                                         {"CN+Rannacher", 0.5, prm.rannacher_steps}};
    CSVWriter csv(prm.output_directory + "/convergence-time.csv", {"scheme_id", "dt", "L2"});
    for (unsigned int s = 0; s < schemes.size(); ++s)
      {
        ConvergenceTable table;
        std::cout << "Temporal convergence study: " << schemes[s].name << std::endl;
        double dt = prm.time_study_dt_max;
        for (unsigned int j = 0; j <= prm.time_study_n_halvings; ++j, dt /= 2.0)
          {
            LinearSwelling<dim> problem(prm);
            const auto          err =
              problem.run(prm.time_study_level, dt, schemes[s].theta, schemes[s].rannacher, false);
            table.add_value("dt", dt);
            table.add_value("L2", err.first);
            csv.row({double(s), dt, err.first});
          }
        table.set_scientific("dt", true);
        table.set_scientific("L2", true);
        table.evaluate_convergence_rates("L2", ConvergenceTable::reduction_rate_log2);
        table.write_text(std::cout);
      }
  }


  template <int dim>
  void dispatch(const Parameters &prm)
  {
    if (prm.mode == "run")
      run_single<dim>(prm);
    else if (prm.mode == "convergence-space")
      run_space_convergence<dim>(prm);
    else
      run_time_convergence<dim>(prm);
  }
} // namespace Step01


int main(int argc, char *argv[])
{
  try
    {
      using namespace Step01;
      ParameterHandler prm_handler;
      Parameters::declare(prm_handler);
      const std::string prm_file = (argc > 1) ? argv[1] : "step-01-linear-diffusion/params/run-1d.prm";
      prm_handler.parse_input(prm_file);
      Parameters prm;
      prm.parse(prm_handler);

      if (prm.dimension == 1)
        dispatch<1>(prm);
      else
        dispatch<2>(prm);
    }
  catch (std::exception &exc)
    {
      std::cerr << "\n----------------------------------------------------\n"
                << "Exception on processing: \n"
                << exc.what() << "\nAborting!\n"
                << "----------------------------------------------------" << std::endl;
      return 1;
    }
  return 0;
}
