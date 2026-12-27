% Generates a Lindblad superoperator from user-specified left-side and
% right-side product superoperators and calibrates it using the experi-
% mental relaxation rate of a user-specified state. Syntax:
%
%              R=lindbladian(A_left,A_right,rho,rlx_rate)
%
% Parameters:
%
%     A_left   - left side product superoperator of the 
%                interaction that is causing relaxation
%                (see operator.m and hamiltonian.m)
%
%     A_right  - right side product superoperator of the
%                same interaction
%
%     rho      - the state vector whose relaxation rate
%                is known from the experiment 
%
%     rlx_rate - experimental relaxation rate of rho
%
% Outputs:
%
%     R        - Lindblad relaxation superoperator indu-
%                ced by the interaction A, such that
%                real(<rho|R|rho>)/norm(rho,2)^2 = -rlx_rate
%
% For positive rates the unscaled overlap must be negative and
% real to relative tolerance 1e-10. Calibration uses its real part.
%
% Note: the basis must retain intermediate states of the sided
%       products. Calibration on rho cannot recover lost pathways
%       for other states. If necessary, construct and calibrate R
%       in a larger basis, then project the completed generator.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=lindbladian.m>

function R=lindbladian(A_left,A_right,rho,rlx_rate)

% Check consistency
grumble(A_left,A_right,rho,rlx_rate);

% Generate a Lindbladian
R=A_left*A_right'-(A_left'*A_left+A_right*A_right')/2;

% Remove the arbitrary scale of the user-supplied state
rho=rho/norm(rho,2);

% Require a measurable projection onto the calibration state
action=R*rho;
overlap=rho'*action;
if abs(overlap)<=1e-10*norm(action,2)
    error('the operator supplied does not appear to relax the given state.');
end

% Keep the Lindblad multiplier real and non-negative
if rlx_rate==0
    R=0*R;
elseif (real(overlap)>=0)||(abs(imag(overlap))>1e-10*abs(overlap))
    error('positive rates require a negative real relaxation overlap.');
else
    R=-rlx_rate*R/real(overlap);
end

end

% Consistency enforcement
function grumble(A_left,A_right,rho,rlx_rate)
if (~isnumeric(A_left))||(~isnumeric(A_right))||...
   (~isnumeric(rho))||(~isnumeric(rlx_rate))
    error('all inputs must be numeric.');
end
if (~isnumeric(rlx_rate))||(~isscalar(rlx_rate))||...
   (~isreal(rlx_rate))||(~isfinite(rlx_rate))||(rlx_rate<0)
    error('rlx_rate must be a finite non-negative real number.');
end
if norm(rho,2)==0
    error('rho must not be a zero vector.');
end
end

% Morality, it could be argued, represents the way that people
% would like the world to work, wheareas economics represents
% how it actually does work.
%
% Steven D. Levitt, "Freakonomics"

