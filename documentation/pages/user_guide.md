# User guide {#user_guide}

Neko-TOP is an extension of the Neko library, and as such it requires the Neko
library to be installed. The Neko library also has a number
of dependencies, such as the JSON-Fortran library, which is used for reading and
writing JSON files, and the PFUnit library, which is used for unit testing.

- \subpage installation
  - [Dependencies](@ref installation-external)
  - [Quick-start compilation](@ref installation-quick)
  - [ADIOS2 and Python for POD state recovery](@ref installation-pod)
  - [Cluster Guides](@ref clusters)
  - [POD state recovery on LUMI-G](@ref lumi-pod)
  - [Using an installed Neko-TOP](@ref external_project)
- \subpage configuration
  - [Case file structure](@ref configuration-case-file)
  - [Design types](@ref design_types)
- \subpage examples
  - [Running the examples](@ref examples-running)
  - [Creating a new case](@ref examples-new)
  - [Case files and meshes](@ref examples-data)
  - [Advanced example setups](@ref examples-advanced)
- [Unsteady simulations](@ref unsteady_simulation)
  - [Checkpoint-based state recovery](@ref unsteady_checkpoint)
  - [POD state recovery](@ref unsteady_pod)
