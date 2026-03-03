function Kphys = buildKphys(p, t, mask)
% buildKphys: stiffness matrix assembled ONLY from elements whose
% 3 nodes are physical (mask==true), matching objectiveGradMismatch().

Nn = size(p,1);
Ne = size(t,1);

I = zeros(9*Ne,1);
J = zeros(9*Ne,1);
V = zeros(9*Ne,1);
idx = 0;

for e = 1:Ne
    nodes = t(e,:);

    if ~(mask(nodes(1)) && mask(nodes(2)) && mask(nodes(3)))
        continue;
    end

    x = p(nodes,1);
    y = p(nodes,2);

    twoA = (x(2)-x(1))*(y(3)-y(1)) - (x(3)-x(1))*(y(2)-y(1));
    A = 0.5 * abs(twoA);
    if A == 0
        continue;
    end

    b1 = y(2) - y(3);  c1 = x(3) - x(2);
    b2 = y(3) - y(1);  c2 = x(1) - x(3);
    b3 = y(1) - y(2);  c3 = x(2) - x(1);

    denom = twoA; % signed
    g1 = [b1; c1] / denom;
    g2 = [b2; c2] / denom;
    g3 = [b3; c3] / denom;

    G = [g1 g2 g3];          % 2 x 3
    Ke = A * (G' * G);       % 3 x 3, Ke_ij = A * (gradNi·gradNj)

    % scatter-add to sparse triplets
    for a = 1:3
        for b = 1:3
            idx = idx + 1;
            I(idx) = nodes(a);
            J(idx) = nodes(b);
            V(idx) = Ke(a,b);
        end
    end
end

I = I(1:idx); J = J(1:idx); V = V(1:idx);
Kphys = sparse(I, J, V, Nn, Nn);
end