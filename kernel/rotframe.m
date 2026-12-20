% Rotating frame transformation with respect to specified spins
% by perturbation theory or a one-period logarithm. See the method
% described in https://doi.org/10.1063/1.4928978 Syntax:
%
%           Hr=rotframe(spin_system,H0,H,isotope,order)
%
% Parameters:
%
%    spin_system - spin system with assumptions set by assume();
%                  the selected isotope must still be in the
%                  laboratory frame under those assumptions
%
%    H0      - carrier Hamiltonian with respect to which the
%              rotating frame transformation is to be done
%
%    H       - laboratory frame Hamiltonian H0+H1 that is to
%              be transformed into the rotating frame 
%
%    isotope - string, such as '1H', specifying the spins
%              with respect to which the transformation is
%              being computed
%
%    order   - positive integer perturbation order, 0 for
%              H-H0, or Inf for the one-period logarithm
%
% Outputs:
%
%    Hr      - rotating frame Hamiltonian
%
% Notes: for the signed frame period T, intrep requires
%        norm(expm(-1i*H0*T)-I,1)<=1e-6 and norm(H-H0,1)<=norm(H0,1).
%        Inf uses (1i/T)*logm(expm(-1i*H*T)), not a series limit.
%        Away from the branch cut the principal logarithm folds
%        phases, so evolution may differ between period boundaries.
%
%        The auxiliary matrix method is massively faster than
%        either commutator series or diagonalisation.
%
%        Numerical frames are refused for all spins under nmr
%        and cavity; electrons under esr, deer, deer-zz, and
%        spin-phonon; and spin-1/2 nuclei under qnmr. Nuclei
%        under electron-only rotating sets and higher-spin
%        nuclei under qnmr remain in the laboratory frame.
%
%        Numerical frames are not implemented for carrier-free
%        solid-effect components se_dnp_h+, se_dnp_h-, and
%        se_dnp_h0; these are not laboratory Hamiltonians H0+H1.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=rotframe.m>

function Hr=rotframe(spin_system,H0,H,isotope,order)

% Check consistency
grumble(spin_system,H0,H,isotope,order);

% Compute the period
switch spin_system.bas.formalism
    
    case {'zeeman-liouv','sphten-liouv'}
        
        % Liouville space period for H0
        T=-2*pi/(spin(isotope)*spin_system.inter.magnet);
        
    case {'zeeman-hilb','zeeman-wavef'}

        % Hilbert space period for H0
        T=-4*pi/(spin(isotope)*spin_system.inter.magnet);

    otherwise

        % Complain and bomb out
        error('unknown formalism specification.');

end

% Run the interaction representation transformation
Hr=intrep(spin_system,H0,H,T,order);

end

% Consistency enforcement
function grumble(spin_system,H0,H,isotope,order)
if ~ischar(isotope)
    error('isotope must be a character string');
end
if ~isfield(spin_system.inter,'assumptions')
    error('assumption information is missing, call assume() first.');
end
if ismember(spin_system.inter.assumptions,{'se_dnp_h+','se_dnp_h-','se_dnp_h0'})
    error('numerical frames for solid-effect Hamiltonian components are not implemented.');
end
if ismember(spin_system.inter.assumptions,{'nmr','cavity'})
    error('all spins are already in the rotating frame.');
end
if ismember(spin_system.inter.assumptions,{'esr','deer','deer-zz','spin-phonon'})&&...
   (isotope(1)=='E')
    error('electrons are already in the rotating frame.');
end
[~,mult]=spin(isotope);
if ismember(spin_system.inter.assumptions,{'qnmr'})&&(mult==2)
    error('spin 1/2 nuclei are already in the rotating frame.');
end
if (~ishermitian(H))||(~ishermitian(H0))
    error('both H and C must be Hermitian.');
end
if ((~isreal(order))||(order<0)||(mod(order,1)~=0))&&(~isinf(order))
    error('order must be a non-negative real integer.');
end
end

% Finally, I acknowledge the financial support of EPSRC in its best,
% that is, the responsive mode. This Nobel Prize would be absolutely
% impossible without this mode.  [...]  However, I can offer no nice
% words for the EU Framework Programmes which, except for the Europe-
% an Research Council, can be praised only by europhobes for discre-
% diting the whole idea of an effectively working Europe.
%
% Andre Geim's Nobel Lecture, 2010

