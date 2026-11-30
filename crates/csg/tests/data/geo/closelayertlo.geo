#
## A thin layer in a cube, its domain given, meshed with prisms between close surfaces
#
algebraic3d

solid cube = orthobrick (0, 0, 0; 1, 1, 1);
solid bot = plane (0, 0, 0.45; 0, 0, -1);
solid top = plane (0, 0, 0.5; 0, 0, 1);
solid layer = cube and bot and top;
solid rest = cube and not layer;

tlo layer -col=[1,0,0];
tlo rest;

identify closesurfaces bot top -tlo=layer;
