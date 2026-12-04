function psi = radialState(x, ell, beta, c)
    psi = zeros(size(x));
    for n = 1:length(beta)
        phi = sqrt(2) * besselj(abs(ell), beta(n)*x) / besselj(abs(ell)+1, beta(n));
        psi = psi + c(n) * phi;
    end
end