# What CI builds and tests

Keep this table up to date when you change a workflow in this folder.

A new push to a pull request cancels the runs of the push before it. A pull
request that changes only documentation (`*.md`, licenses, `CITATION.cff`,
`.zenodo.json`, `.gitignore`) starts none of the workflows below. Those marked
with * start only when a file in the workflow's `paths` changes.

| Workflow | Configurations | Pull request | Push to master | Weekly |
|---|---|---|---|---|
| Functional tests | g++ 13, 2D and 3D, `opt=2`; 3D also `opt=-1` | yes | yes | |
| Basic build | g++ 13, 2D and 3D, `opt=0 openmp=0` | yes | yes | |
| OMP g++ matrix * | g++ 8, 9 and 15, 2D and 3D | yes | | |
| OMP g++ matrix | g++ 10 to 14, 2D and 3D | | | yes |
| nvc build | nvc++ 25.7 and 26.5, 2D and 3D: `openacc=1`, `openacc=1 nprof=1`, `nprof=1 opt=0` | yes | yes | |
| macOS build | Apple clang, 2D and 3D, `opt=0 openmp=0` and `opt=2` | yes | yes | |
| C++20 compatibility * | g++ 15, clang 18 and MPI as C++20, 2D and 3D | yes | build inputs only | |
| MPI tests * | g++ 13, 2D and 3D, serial and `usempi=1` | yes | | |
| Backward compatibility | the last five merges' output, read by the current code | yes | yes | |
| Exodus, GoSPL, GWB build | `useexo=1` (3D), `usegospl=1` (3D), `usegwb=1` (2D and 3D) | yes | yes | |
| Docker * | g++ 11 and clang 14, with and without GoSPL, amd64 and arm64 | yes | yes | yes |

The OMP g++ matrix, C++20, MPI, Backward compatibility, nvc and Docker workflows
can also be started by hand on any branch (*Actions* > *Run workflow*).
