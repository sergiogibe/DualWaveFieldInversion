function showResults(p, t, m, nfig)
figure(nfig);
c_est = 1./sqrt(m);
trisurf(t, p(:,1), p(:,2), c_est, 'EdgeColor','none'); view(2); axis equal tight;
end