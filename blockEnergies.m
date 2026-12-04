function Eb = blockEnergies(gamma, N, lmax, Z)
    Eb = zeros(N, 2*lmax+1);
    for ell = -lmax:lmax
        beta = Z(1:N, abs(ell)+1);
        h    = buildBlock(ell, gamma, beta);
        Eb(:, ell+lmax+1) = sort(eig(h));
    end
end