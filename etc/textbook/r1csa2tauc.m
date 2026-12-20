% Estimates the rotational correlation time from the 
% longitudinal CSA relaxation rate. Syntax:
%
%        tauc=r1csa2tauc(R1,del_sq,B0,isotope)
%
% Parameters:
%
%    R1      - rank-two longitudinal CSA rate in inverse seconds
%              at the bare Zeeman frequency abs(B0*spin(isotope))
%
%    del_sq  - dimensionless squared rank-two invariant, second
%              output of blinv(1e-6*Z_ppm) for a CSA tensor in ppm
%
%    B0      - magnetic field in tesla; the bare Zeeman
%              frequency must be nonzero
%
%    isotope - isotope specification string, e.g. '1H'
%
% Outputs:
%
%    tauc    - two correlation times in ascending order, seconds
%              (coincident at the maximum rate)
%
% Unlike rlx_csa, this inversion excludes the rank-one contribution
% and the isotropic shift of the Zeeman frequency.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=r1csa2tauc.m>

function tauc=r1csa2tauc(R1,del_sq,B0,isotope)

% Check consistency
grumble(R1,del_sq,B0,isotope);

% Express the quadratic in terms of the peak rate to avoid omega^4
omega=abs(B0*spin(isotope));
peak=del_sq*omega/15;

% Solve the quadratic equation, larger root first to avoid cancellation
tauc(2)=(peak+sqrt((peak-R1)*(peak+R1)))/(omega*R1);
tauc(1)=1/(omega^2*tauc(2));

% Check for imaginary components
if (~isreal(tauc(1)))&&(~isreal(tauc(2)))
    error('no real solutions - physically impossible case.');
end

end

% Consistency enforcement
function grumble(R1,del_sq,B0,isotope)
if (~isnumeric(R1))||(~isreal(R1))||...
   (~isscalar(R1))||(R1<=0)
    error('R1 must be a positive real number.');
end
if (~isnumeric(del_sq))||(~isreal(del_sq))||...
   (~isscalar(del_sq))||(del_sq<=0)
    error('del_sq must be a positive real number.');
end
if (~isnumeric(B0))||(~isreal(B0))||(~isscalar(B0))
    error('B0 must be a real number.');
end
if ~ischar(isotope)
    error('isotope must be a character string.');
end
end

% Yet again, the attack is described as 'cowardly'. This 
% is simply untrue: it must require immense, though repel-
% lent, courage to blow yourself up.
%
% Charles Moore

