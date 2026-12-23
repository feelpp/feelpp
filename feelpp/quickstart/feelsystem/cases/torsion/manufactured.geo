SetFactory("OpenCASCADE");
Box(1) = {0, 0, 0, 1, 1, 1};
Physical Volume("Solid") = {1};
Physical Surface("Boundary") = {1, 2, 3, 4, 5, 6};
Mesh.CharacteristicLengthMin = 0.45;
Mesh.CharacteristicLengthMax = 0.45;
Mesh.ElementOrder = 2;
