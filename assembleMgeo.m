function mlump = assembleMgeo(p, t)
Np = size(p,1);
Ne = size(t,1);
mlump = zeros(Np,1);

for e = 1:Ne
    nodes = t(e,:);
    x = p(nodes,1); y = p(nodes,2);
    A = 0.5*det([1 x(1) y(1); 1 x(2) y(2); 1 x(3) y(3)]);
    A = abs(A);
    mlump(nodes) = mlump(nodes) + A/3;
end
end