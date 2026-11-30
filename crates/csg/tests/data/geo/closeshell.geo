#
## A thin spherical shell between close surfaces
#
algebraic3d

solid outer = sphere (0, 0, 0; 1);
solid inner = sphere (0, 0, 0; 0.9);
solid shell = outer and not inner;

tlo shell;

identify closesurfaces inner outer;
