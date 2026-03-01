function showMesh(p, t)
figure; 
triplot(t, p(:,1), p(:,2), 'k-');
axis equal tight;
xlabel('x'); ylabel('y');
end