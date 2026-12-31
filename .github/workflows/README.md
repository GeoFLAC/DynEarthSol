# What CI builds and tests

Each workflow answers one question. Keep this page up to date when you change a
workflow in this folder.

| Workflow | Question | Configurations | Pull request starts it on |
|---|---|---|---|
| Compile | Does each compiler accept the code? | g++ 8, 9 and 15, and clang 18; 2D and 3D, `opt=2`. g++ 15 and clang also parse it as C++20, g++ 15 also the OpenACC code. Weekly: g++ 10 to 14 | sources |
| Features | Do the debug build and the optional parts work? | `opt=0 openmp=0` in 2D and 3D; with `fieldcheck=1`, `usegwb=1` in 2D and `useexo=1 usegospl=1 usegwb=1` in 3D; these two also check the cfg files of the examples | any file but documentation |
| Functional tests | Are the results right? | g++ 13, `fieldcheck=1`, 2D and 3D, `opt=2`; 3D also `opt=-1` | any file but documentation |
| MPI tests | Does MPI give the serial results? | `fieldcheck=1`, 2D and 3D, serial and `usempi=1`; the MPI code parsed as C++20 | sources and its tests |
| Backward compatibility | Does earlier output still read? | the output of the last five merges, read by the current code without `fieldcheck=1`, as users build it | any file but documentation |
| nvc build | Does the GPU build pass? | nvc++ 25.7 and 26.5, 2D and 3D: `openacc=1`, `openacc=1 nprof=1`, `openacc=1 nofma=1` for an AVX-512 host, `nprof=1 opt=0`; the submodules of a new worktree and of a local clone without a network | sources and its image |
| macOS build | Does the README's macOS path work? | Apple clang, 2D and 3D, `opt=0 openmp=0` and `opt=2`; a leak check | sources |
| Docker | Do the user images build and run? | g++ 11 with GoSPL on amd64, clang 14 without on arm64; on master and weekly all eight images; GoSPL also in a build with `fieldcheck=1` | the files the images use |

*Sources* are the C and C++ files, the Makefile and what it reads, and the
submodules; the `paths` of each workflow list them. *Documentation* is `*.md`,
licenses, `CITATION.cff`, `.zenodo.json` and `.gitignore`.

**When.** A new push to a pull request cancels the runs of the push before it. A
merge starts only Docker, and only for its files. *Nightly* runs the other
workflows on master if master has moved, and again after a failure. Weekly:
g++ 10 to 14 and all Docker images. Every workflow can be started by hand on any
branch (*Actions* > *Run workflow*).

The rest is not a check: `ci-image-*` builds, copies and deletes the images the
jobs run in, `rerun-infra-failures` repeats a run that only a missing runner or a
refused container stopped, `notify-*` tells other repositories, and
`release-with-submodules-and-zenodo` packages a release.

## Rules

1. **One question, one owner.** Before you add a check, find the workflow whose
   question it answers. A new workflow needs a new question.
2. **A workflow is one question and one trigger, a job is one image and
   toolchain, a step is one check.**
3. **A push may use 20 jobs at once.** That is GitHub's limit for all of GeoFLAC's
   repositories together, 5 of them on macOS. A push now uses at most 18, with the
   4 of CodeQL, plus 2 when Docker starts. More jobs wait in a queue and delay the
   next push, so add a step before you add a job.
4. **Split a job only when it is the longest one and there is room for it.** Fuse
   jobs that share an image and end well before the longest one.
5. **Use the cheapest form that can fail.** Parse for a language or deprecation
   error, build for an OpenMP or link error, run for a result.
6. **Do not build the same thing twice in one job.** Order the steps so that the
   next build changes one flag.
7. **A pull request runs what it can break. The night runs the same on master.
   Weekly runs what breaks without a commit, such as a new package, or never failed
   alone.**
8. **To drop or move a check, show its failure history** in the pull request.

## To add

| What | Where |
|---|---|
| A test of results | a row in `tests/functional/run_tests.py` |
| A job that runs DES | `fieldcheck=1` in its build, or its runs do not check the fields |
| A g++ version | first `ci-image-copy.yml`, whose run on master copies its image; then `compile.yml` |
| An optional library or make switch | its flags in the last 3D build of `features.yml`, and a step that runs it |
| An nvc++ version | a row of `IMAGES` in `ci-image-resolve.yml`, a stage in `docker/Dockerfile.cuda`, and a job like `nvc-build-26` |
| A package that the Linux jobs need | `docker/Dockerfile.ci` |
| A workflow | its name in `nightly.yml`, and a row above |
