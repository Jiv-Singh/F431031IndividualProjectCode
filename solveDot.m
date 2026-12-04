function [E, L] = solveDot(gamma, N, lmax, Z)
% SOLVEDOT  All eigenvalues of the circular dot sorted with L labels.
%   Uses N basis states for each L from -lmax to +lmax, and the zeros table Z.

    E = [];                                   % will hold every eigenvalue
    L = [];                                   % will hold the ell each one came from

    for ell = -lmax:lmax
        beta = Z(1:N, abs(ell)+1);            % zeros for this block
        h    = buildBlock(ell, gamma, beta);  % N-by-N block
        e    = eig(h);                        % its N eigenvalues
        E    = [E; e];                        % append them to the list
        L    = [L; ell*ones(N,1)];            % remember which L they belong to
    end

    [E, order] = sort(E);                     % sort all eigenvalues together
    L = L(order);                             % keep the L labels in step
end