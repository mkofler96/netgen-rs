#
## A tetrahedron given as a polyhedron, with a boundary condition per face
#
algebraic3d

solid poly = polyhedron (0, 0, 0; 1, 0, 0; 0, 1, 0; 0, 0, 1;;
                         1, 3, 2; 1, 2, 4; 1, 4, 3; 2, 3, 4) -bc=[1, 2, 3, 4] -maxh=0.3;

tlo poly;
