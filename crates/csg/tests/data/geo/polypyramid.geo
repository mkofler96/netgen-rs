#
## A brick with a pyramid on top, the pyramid given as a polyhedron with a
## quadrilateral base
#
algebraic3d

solid brick = orthobrick (0, 0, 0; 1, 1, 1);
solid pyr = polyhedron (0, 0, 1; 1, 0, 1; 1, 1, 1; 0, 1, 1; 0.5, 0.5, 1.6;;
                        1, 4, 3, 2; 1, 2, 5; 2, 3, 5; 3, 4, 5; 4, 1, 5)
                        -bcname=[base, south, east, north, west];

solid main = brick or pyr;

tlo main;
