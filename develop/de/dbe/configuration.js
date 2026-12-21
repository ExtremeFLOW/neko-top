var configuration =
[
    [ "Case file structure", "de/dbe/configuration.html#configuration-case-file", null ],
    [ "Optimization Solver settings", "de/dbe/configuration.html#configuration-solver", [
      [ "Common solver settings", "de/dbe/configuration.html#configuration-solver-common", null ],
      [ "The Method of Moving Asymptotes (MMA)", "de/dbe/configuration.html#configuration-solver-mma", [
        [ "Parameters that only apply with constraints", "de/dbe/configuration.html#autotoc_md73", null ],
        [ "MMA configuration options", "de/dbe/configuration.html#autotoc_md74", null ],
        [ "MMA subproblem and asymptote options", "de/dbe/configuration.html#autotoc_md75", null ],
        [ "Design bounds and MMA coefficients", "de/dbe/configuration.html#autotoc_md76", null ],
        [ "Scaling options", "de/dbe/configuration.html#autotoc_md77", null ]
      ] ],
      [ "Steepest descent with move limits", "de/dbe/configuration.html#configuration-solver-steepest-descent", [
        [ "The update", "de/dbe/configuration.html#configuration-solver-steepest-descent-update", null ],
        [ "Only unconstrained problems", "de/dbe/configuration.html#configuration-solver-steepest-descent-unconstrained", null ],
        [ "Convergence", "de/dbe/configuration.html#configuration-solver-steepest-descent-convergence", null ],
        [ "Bounds and the Brinkman mask", "de/dbe/configuration.html#configuration-solver-steepest-descent-bounds", null ],
        [ "The CSV column", "de/dbe/configuration.html#configuration-solver-steepest-descent-csv", null ],
        [ "Checkpointing and restart", "de/dbe/configuration.html#configuration-solver-steepest-descent-checkpoint", null ]
      ] ],
      [ "Custom optimizers", "de/dbe/configuration.html#configuration-solver-custom", [
        [ "Writing the type", "de/dbe/configuration.html#autotoc_md78", null ],
        [ "Registering the type", "de/dbe/configuration.html#autotoc_md79", null ]
      ] ],
      [ "Checkpointing and restart", "de/dbe/configuration.html#configuration-checkpointing", null ]
    ] ],
    [ "Adjoint over-integration (dealiasing)", "de/dbe/configuration.html#configuration-adjoint-dealias", [
      [ "Default behaviour", "de/dbe/configuration.html#configuration-adjoint-dealias-default", null ],
      [ "Scalar coupling term", "de/dbe/configuration.html#configuration-adjoint-dealias-coupling", null ]
    ] ],
    [ "Adjoint scalar solver settings", "de/dbe/configuration.html#configuration-adjoint-scalar-solver", null ],
    [ "Additional reading", "de/dbe/configuration.html#configuration-additional", null ],
    [ "Design Types", "d2/df0/design_types.html", [
      [ "Overview", "d2/df0/design_types.html#design_types-overview", null ],
      [ "Brinkman Design", "d2/df0/design_types.html#design_types-brinkman", [
        [ "JSON keys", "d2/df0/design_types.html#design_types-brinkman-keys", null ],
        [ "<span class=\"tt\">initial_distribution</span> options", "d2/df0/design_types.html#design_types-brinkman-initial", [
          [ "Uniform", "d2/df0/design_types.html#autotoc_md80", null ],
          [ "Point zone", "d2/df0/design_types.html#autotoc_md81", null ],
          [ "Field file", "d2/df0/design_types.html#autotoc_md82", null ]
        ] ]
      ] ],
      [ "Simple Design", "d2/df0/design_types.html#design_types-simple", [
        [ "JSON keys", "d2/df0/design_types.html#design_types-simple-keys", null ]
      ] ],
      [ "Custom designs", "d2/df0/design_types.html#design_types-custom", [
        [ "Writing the type", "d2/df0/design_types.html#design_types-custom-type", null ],
        [ "Declaring a mass matrix", "d2/df0/design_types.html#design_types-custom-mass", null ],
        [ "Registering the type", "d2/df0/design_types.html#design_types-custom-register", null ]
      ] ]
    ] ],
    [ "Mapping cascade", "de/d85/mapping_cascade.html", [
      [ "Mappings", "de/d85/mapping_cascade.html#mapping_list", [
        [ "PDE based filter", "de/d85/mapping_cascade.html#mapping_PDE_filter", null ],
        [ "Linear mapping", "de/d85/mapping_cascade.html#mapping_linear", null ],
        [ "RAMP mapping", "de/d85/mapping_cascade.html#mapping_RAMP", null ],
        [ "Borrvall &amp; Petersson mapping", "de/d85/mapping_cascade.html#mapping_Borrvall_Petersson", null ],
        [ "SIMP mapping", "de/d85/mapping_cascade.html#mapping_SIMP", null ],
        [ "Heaviside mapping", "de/d85/mapping_cascade.html#mapping_heaviside_mapping", null ]
      ] ]
    ] ],
    [ "Objectives and constraints", "d2/d86/objectives_and_constraints.html", [
      [ "Objectives", "d2/d86/objectives_and_constraints.html#objectives", [
        [ "Time integration for unsteady objectives", "d2/d86/objectives_and_constraints.html#objectives_time_integration", null ],
        [ "Weights", "d2/d86/objectives_and_constraints.html#objectives_weight", null ],
        [ "Viscous dissipation", "d2/d86/objectives_and_constraints.html#objective_dissipation", null ],
        [ "Brinkman dissipation", "d2/d86/objectives_and_constraints.html#objective_velocity_penalty", null ],
        [ "Scalar mixing", "d2/d86/objectives_and_constraints.html#objective_scalar_mixing", null ]
      ] ],
      [ "Constraints", "d2/d86/objectives_and_constraints.html#constraints", [
        [ "Volume constraint", "d2/d86/objectives_and_constraints.html#constraint_volume", null ]
      ] ],
      [ "Custom objectives and constraints", "d2/d86/objectives_and_constraints.html#objectives_custom", [
        [ "Writing the type", "d2/d86/objectives_and_constraints.html#autotoc_md87", null ],
        [ "Registering the type", "d2/d86/objectives_and_constraints.html#autotoc_md88", null ]
      ] ]
    ] ],
    [ "Simulation components", "d0/d73/simulation_components.html", "d0/d73/simulation_components" ],
    [ "Unsteady simulations", "d1/dcc/unsteady_simulation.html", [
      [ "Variable time step", "d1/dcc/unsteady_simulation.html#autotoc_md96", null ],
      [ "Checkpoint-based state recovery", "d1/dcc/unsteady_simulation.html#unsteady_checkpoint", [
        [ "Parameters", "d1/dcc/unsteady_simulation.html#autotoc_md97", null ],
        [ "Linear algorithm", "d1/dcc/unsteady_simulation.html#autotoc_md98", null ],
        [ "Limitations of the recompute", "d1/dcc/unsteady_simulation.html#autotoc_md99", null ]
      ] ],
      [ "POD state recovery", "d1/dcc/unsteady_simulation.html#unsteady_pod", [
        [ "What it is and when to use it", "d1/dcc/unsteady_simulation.html#pod_overview", null ],
        [ "What is rebuilt and what it means for accuracy", "d1/dcc/unsteady_simulation.html#pod_accuracy", [
          [ "Measured agreement with the checkpoint recovery", "d1/dcc/unsteady_simulation.html#pod_measured", null ],
          [ "Judging a run", "d1/dcc/unsteady_simulation.html#pod_judging", null ]
        ] ],
        [ "Case file parameters", "d1/dcc/unsteady_simulation.html#pod_parameters", null ],
        [ "Limits", "d1/dcc/unsteady_simulation.html#pod_limits", null ],
        [ "Choosing n_modes, i_stream and batch_size", "d1/dcc/unsteady_simulation.html#pod_sizing", null ],
        [ "The coupled run", "d1/dcc/unsteady_simulation.html#pod_runtime", [
          [ "Files in the run directory", "d1/dcc/unsteady_simulation.html#pod_files", null ],
          [ "Which log to read", "d1/dcc/unsteady_simulation.html#pod_logs", null ]
        ] ],
        [ "Failure behaviour", "d1/dcc/unsteady_simulation.html#pod_failure", [
          [ "Troubleshooting", "d1/dcc/unsteady_simulation.html#pod_troubleshooting", null ]
        ] ],
        [ "Environment variables", "d1/dcc/unsteady_simulation.html#pod_env", null ]
      ] ]
    ] ]
];