% Stream the secular spin-1/2 Hahn pair product. Syntax:
%
%   [echo,omitted]=cce_pair_product(xyz,axis,hf,dipolar,exchange,times,atol,bytes)
%
% Parameters:
%
%    xyz      - N-by-3 nuclear coordinates in a common length unit
%
%    axis     - 3-by-1 unit field direction in the coordinate frame
%
%    hf       - N-by-1 longitudinal hyperfine coefficients in rad/s
%
%    dipolar  - nuclear point-dipole prefactor in rad/s times length cubed
%
%    exchange - sparse N-by-N lower triangle of isotropic bath exchange in rad/s
%
%    times    - nonnegative column of total echo times in seconds
%
%    atol     - absolute echo-loss budget for screening weak pairs
%
%    bytes    - positive working-memory budget in bytes
%
% Outputs:
%
%    echo     - column of normalised Hahn echo amplitudes
%
%    omitted  - uniform bound on screened echo loss, excluding roundoff
%
% The two branches in the flip-flop subspace are
% H_±=[-(Dzz-2*J)*sigma_x ± delta_A*sigma_z]/4, up to identity.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cce_pair_product.m>

function [echo,omitted]=cce_pair_product(xyz,axis,hf,dipolar,exchange,times,atol,bytes)

% Check consistency
grumble(exchange);

% The direct numerical interface includes every bath pair
[echo,omitted]=cce_hahn_blocks(xyz,axis,hf,dipolar,exchange,[],times,atol,bytes);

end

% Consistency enforcement
function grumble(exchange)
if ~istril(exchange)
    error('supply isotropic bath exchange in the lower triangle only.');
end
end

