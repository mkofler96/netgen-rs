algebraic3d
solid p1 = plane (0, 0, 0; 0, 0, -1);
solid p2 = plane (1, 1, 1; 0, 0, 1);
solid cube = p1 and p2 and plane (0, 0, 0; 0, -1, 0) and plane (1, 1, 1; 0, 1, 0)
         and plane (0, 0, 0; -1, 0, 0) and plane (1, 1, 1; 1, 0, 0);
tlo cube;
identify periodic p1 p2;
