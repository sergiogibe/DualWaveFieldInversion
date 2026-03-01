function g_out = smoothGradientGrid(g_in, nx, ny, sigma_cells)
% g_in: Nn x 1
% sigma_cells: Gaussian std dev in GRID CELLS (e.g., 1.0, 2.0, 3.0)

G = reshape(g_in, ny+1, nx+1);   % note: meshGen uses (ny+1, nx+1)
G = imgaussfilt(G, sigma_cells);
g_out = G(:);
end