The C source files and header in this directory were copied without changes from
the OpenMP CPU implementation in [XSBench](https://github.com/ANL-CESAR/XSBench/tree/ba08e5221af6106252b866e50ea123c69d31a4e2/openmp-threading).
The MIT license is reproduced in [LICENSE](LICENSE). The notice for the vendored
parallel sorting code remains in Simulation.c. The original program is described in
[Tramm et al., PHYSOR 2014](https://www.mcs.anl.gov/papers/P5064-0114.pdf).

Revision: ba08e5221af6106252b866e50ea123c69d31a4e2

Source paths: openmp-threading/{GridInit.c,Main.c,Materials.c,Simulation.c,XSbench_header.h,XSutils.c,io.c}

The comparison harness, bitmap, controls and verifier are in the project's src
directory. Their interpolation expression and synthetic input generation follow
XSBench. The separate stock executable is built from the vendored sources.
