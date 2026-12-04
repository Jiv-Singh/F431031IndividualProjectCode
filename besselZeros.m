function beta = besselZeros(ell, N)
% fucntion to find where sign changes for zeros, refine them with the root
% finder, and then return them

    ell  = abs(ell);          % J_ell and J_-ell have the same zeros
    dx   = 0.01;              % grid spacing, far below the zero spacing (about pi)
    xmax = ell + 4*N;         % first guess for how far we need to look

    while true
        x   = 0:dx:xmax;
        J   = besselj(ell, x);
        left    = sign(J(1:end-1));      % sign at each grid point except the last
        right   = sign(J(2:end));        % sign at the next grid point along
        check = left .* right < 0;     % true where the two neighbours have opposite signs
        idx     = find(check);         % positions of those gaps, in increasing order
        if length(idx) >= N   % when it finds enough N, leave the loop
            break
        end
        xmax = 2*xmax;        % not enough, so look twice as far and repeat
    end

    beta = zeros(N, 1);
    for i = 1:N % go through the first N gaps
        beta(i) = fzero(@(t) besselj(ell, t), [x(idx(i)), x(idx(i)+1)]); % this makes a smaller function with input t, and then takes grid points
        % to the left and right of the idx(i) position for fzero function
    end
end