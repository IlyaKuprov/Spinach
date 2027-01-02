% Coherent state of a bosonic mode. Builds the normalised trunca-
% tion of the coherent state with the specified amplitude on the
% specified bosonic mode, with maximally mixed spectators.
% Syntax:
%
%               rho=coherent(spin_system,mode,alpha)
%
% Parameters:
%
%    mode   - index of a bosonic mode in sys.isotopes
%
%    alpha  - coherent state amplitude, a complex scalar
%
% Outputs:
%
%    rho    - density matrix of trace equal to the concentration
%             (zeeman-hilb) or its vectorisation (zeeman-liouv)
%
% Note: the Fock space truncation of the mode chops the tail of
%       the Poisson distribution; the state is renormalised after
%       the truncation and the lost weight is reported. Segmented
%       substance inputs are not yet supported.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=coherent.m>

function rho=coherent(spin_system,mode,alpha)

% Check consistency
grumble(spin_system,mode,alpha);

% Anchor the amplitudes at the largest retained Poisson probability
nlev=spin_system.comp.mults(mode);
alpha=double(alpha);
intensity=abs(alpha)^2;
peak=min(floor(intensity),nlev-1);
amps=zeros(1,nlev);
amps(peak+1)=1;

% Recur outwards so that neither factorials nor large powers are needed
for n=peak:-1:1
    amps(n)=amps(n+1)*sqrt(n)/alpha;
end
for n=(peak+1):(nlev-1)
    amps(n+1)=amps(n)*alpha/sqrt(n);
end

% Report the Poisson distribution weight lost to the truncation
lost_weight=gammainc(intensity,nlev,'lower');
report(spin_system,['coherent state truncation lost ' ...
                    num2str(lost_weight,'%0.5g') ' of the norm.']);

% Normalise the truncated state
amps=amps/norm(amps,2);

% Build the mode density matrix
rho_mode=sparse(amps.'*conj(amps));

% Divide the host concentration by the spectator dimension
rho=spin_system.chem.concs(1)*nlev/prod(spin_system.comp.mults);
for n=1:spin_system.comp.nspins
    if n==mode
        rho=kron(rho,rho_mode);
    else
        rho=kron(rho,speye(spin_system.comp.mults(n)));
    end
end

% Convert into the current formalism
switch spin_system.bas.formalism

    case 'zeeman-hilb'

        % Density matrix is already built
        rho=full(rho);

    case 'zeeman-liouv'

        % Stretch the density matrix
        rho=rho(:);

    otherwise

        % Complain and bomb out
        error('coherent states are only available in Zeeman formalisms.');

end

end

% Consistency enforcement
function grumble(spin_system,mode,alpha)
if ~isfield(spin_system,'bas')
    error('basis set information is missing, run basis() before calling this function.');
end
if spin_system.bas.nsubst>1
    error('Spinach:coherent:segmentedZeeman',...
          'multi-substance coherent states are not yet supported.');
end
if (~isnumeric(mode))||(~isscalar(mode))||(~isreal(mode))||...
   (mod(mode,1)~=0)||(mode<1)||(mode>spin_system.comp.nspins)
    error('mode must be the index of a particle in sys.isotopes.');
end
if ~ismember(spin_system.comp.types{mode},{'C','V','T'})
    error('the specified particle is not a bosonic mode.');
end
if (~isnumeric(alpha))||(~isscalar(alpha))||(~isfinite(alpha))
    error('alpha must be a finite complex scalar.');
end
end

