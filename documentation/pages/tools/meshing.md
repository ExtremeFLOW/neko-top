# Meshing {#meshing}

The Neko-TOP library provides a meshing tool, the script `mesh.sh` in the root
of the repository, that allows users to create meshes for their cases. The
meshing tool is designed to work with the Neko-TOP library and the Neko
library.

The meshing tool is a wrapper around a variety of meshing tools, such as
Cubit, Gmsh, and Nek5000. It allows users to create meshes in a variety of
formats, including Exodus II, Gmsh, and Nek5000, before ultimately converting it
to the Neko supported format (`.nmsh`).

## Supported meshing tools
The meshing tool supports the following meshing tools:
- [Cubit](https://www.3ds.com/products-services/catia/products/cubit/)
- [Gmsh](http://gmsh.info/)
- [genmeshbox](https://github.com/ExtremeFLOW/neko/tree/develop/contrib/genmeshbox)

The tools it calls have to be available:

- `cubit` (or `coreform_cubit` or `trelis`) must be on the `PATH` to mesh a
  Cubit journal.
- `exo2nek` converts Exodus files to Nek5000 format. It is taken from the
  `PATH`, from `$NEK5000_DIR/bin`, or built from `$NEK5000_DIR/tools` with
  `maketools`. `NEK5000_DIR` defaults to `external/Nek5000`.
- `rea2nbin` converts Nek5000 meshes to the Neko format. It is taken from the
  `PATH` or from `$NEKO_DIR/bin`.
- `gmsh` and `gmsh2nek` are needed to mesh Gmsh geometry files. `gmsh2nek` is
  taken from the `PATH` or from `$NEKO_DIR/bin`.
- `genmeshbox` (and `prepart`) from Neko are needed to create box meshes.

`NEKO_DIR`, `JSON_FORTRAN_DIR` and `NEK5000_DIR` can be set in the environment
or in `prepare.env`, which `mesh.sh` loads if it exists in the root of Neko-TOP.

## Usage
The meshing tool command line interface depends on the selected meshing tool.
The options of the script are:

| Option                | Description                                                         |
| --------------------- | ------------------------------------------------------------------- |
| `-h`, `--help`        | Print the help.                                                     |
| `-a`, `--all`         | Mesh all input files found in the input folder.                     |
| `-k`, `--keep`        | Keep logs and temporary files.                                      |
| `-r`, `--remesh`      | Mesh again even if the `.nmsh` file already exists.                 |
| `-i`, `--input PATH`  | Input folder (default `data`).                                      |
| `-o`, `--output PATH` | Output folder (default `data_local`).                               |
| `-f`, `--file FILE`   | Name of the output file.                                            |
| `-d`, `--dimension N` | Dimension of the Gmsh mesh handed to `gmsh2nek` (default 2).        |
| `-b`, `--box`         | Create a box mesh with `genmeshbox`.                                |
| `-p`, `--prepart N`   | With `--box`: also pre-partition the mesh in `N` parts (`N > 1`).   |

### genmeshbox
The `genmeshbox` tool is a simple meshing tool that generates a mesh for a
rectangular box. It is a part of the Neko library and can be used to
generate meshes for simple geometries. The command line interface is as follows:

```bash
mesh.sh --box [options] x0 x1 y0 y1 z0 z1 nx ny nz [px py pz]
```

Where:
- `x0`, `x1`, `y0`, `y1`, `z0`, `z1` are the coordinates of the box
- `nx`, `ny`, `nz` are the number of elements in the x, y, and z directions
- `px`, `py`, `pz` determine if a periodic boundary condition should be applied
  in the x, y, and z directions (optional, default is no periodicity)

The mesh is written to `box.nmsh` in the output folder, unless `-f` names
another file. An existing file is kept unless `--remesh` is given.

### Other meshing tools
The other meshing tools, such as Cubit and Gmsh, rely on input files that
define the geometry and mesh parameters. The command line interface for these
tools is typically more complex and requires the user to create input files
that specify the geometry, mesh size, and other parameters. The Neko-TOP library
provides a set of example input files which can be used as a starting point for
creating your own input files.

```bash
mesh.sh [options] input_file
```

The type of the input file is given by its extension:

| Extension       | Input                       | Conversion                                |
| --------------- | --------------------------- | ----------------------------------------- |
| `.jou`          | Cubit journal               | Cubit, `exo2nek`, `rea2nbin`              |
| `.e`, `.exo`    | Exodus II mesh              | `exo2nek`, `rea2nbin`                     |
| `.rea`, `.re2`  | Nek5000 mesh                | `rea2nbin`                                |
| `.geo`          | Gmsh geometry               | `gmsh`, `gmsh2nek`, `rea2nbin`            |

By default the input file is expected to be in the data directory of the
Neko-TOP library and an output file will be created in the data_local
directory. With `--all`, every file of these types in the input folder is
meshed.
