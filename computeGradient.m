function g = computeGradient(mlump, sxy_node, omegas, U, Lambda)

Nn = length(mlump);
nf = length(omegas);

g = zeros(Nn,1);

    for k = 1:nf
        w = omegas(k);
        uk = U(:,k);
        lk = Lambda(:,k);

        g = g + real( (-w^2) * (mlump(:) .* sxy_node(:) .* conj(lk) .* uk) );
    end

end