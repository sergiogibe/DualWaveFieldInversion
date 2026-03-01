function node = findNode(p, x, y)
dx = p(:,1) - x;
dy = p(:,2) - y;
[~, node] = min(dx.^2 + dy.^2);
end