function [j, istate] = radialCurrent(x, ell, gamma, psi)
    j = zeros(size(x));
    k = x > 0;                                          % avoid dividing by x = 0
    j(k) = psi(k).^2 .* (ell./x(k) + gamma*x(k));
    istate = trapz(x, j);                               % area under the j curve
end