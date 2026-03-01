function [p, t] = meshGen(L, nx, ny)
% GENERATES MESH WITH TRIANGULAR ELEMENTS
[xg, yg] = meshgrid(linspace(0,L,nx+1), linspace(0,L,ny+1));
p = [xg(:), yg(:)];
nodeId = reshape(1:(nx+1)*(ny+1), ny+1, nx+1);
t = zeros(2*nx*ny, 3);
k = 0;
for j = 1:ny
    for i = 1:nx
        n1 = nodeId(j,   i);
        n2 = nodeId(j,   i+1);
        n3 = nodeId(j+1, i);
        n4 = nodeId(j+1, i+1);
        % two triangles: (n1,n2,n4) and (n1,n4,n3)
        k = k + 1; t(k,:) = [n1 n2 n4];
        k = k + 1; t(k,:) = [n1 n4 n3];
    end
end
end