# femffusion-github-coupled
Unofficial fork of FEMFFUSION based on the Github release, featuring in-memory coupling enabled by the preCICE library.
Includes an example of FEMFFUSION coupled to an OpenFOAM conduction solver (simplified KRUSTY model). 

The most recent version has been tested with 1st and 2nd order element (cell-averaged) coupling. 

To compile: 

`cmake .`

`make release` (important for fast runtime)

`make -j`

Must use version 9.3.2 of deal.II. 
There is NO WARRANTY.
