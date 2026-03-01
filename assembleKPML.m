function K = assembleKPML(p, t, pmlElem)
Np = size(p,1);
Ne = size(t,1);

I = zeros(9*Ne,1); J = zeros(9*Ne,1);
V = zeros(9*Ne,1);
idx = 0;

for e = 1:Ne
    nodes = t(e,:);
    x = p(nodes,1); y = p(nodes,2);

    A = 0.5*det([1 x(1) y(1); 1 x(2) y(2); 1 x(3) y(3)]);
    A = abs(A);

    % grad Ni = [bi;ci]/(2A)
    b = [y(2)-y(3); y(3)-y(1); y(1)-y(2)];
    c = [x(3)-x(2); x(1)-x(3); x(2)-x(1)];
    dNdx = b/(2*A);
    dNdy = c/(2*A);

    sx = pmlElem.sx(e);
    sy = pmlElem.sy(e);

    % local stiffness: ke_ij = A*( (1/sx)*dNdx_i*dNdx_j + (1/sy)*dNdy_i*dNdy_j )
    ke = A*((1/sx)*(dNdx*dNdx.') + (1/sy)*(dNdy*dNdy.'));

    for a = 1:3
        for b2 = 1:3
            idx = idx + 1;
            I(idx) = nodes(a);
            J(idx) = nodes(b2);
            V(idx) = ke(a,b2);
        end
    end
end

K = sparse(I,J,V,Np,Np);
end