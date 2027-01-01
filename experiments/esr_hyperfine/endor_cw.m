% Fast approximate simulation of isotropic continuous-wave ENDOR 
% pulse sequence - essentially an NMR spectrum weighted by hyper-
% fine couplings is recorded. Syntax:
%
%            fid=endor_cw(spin_system,parameters,H,R,K)
%
% Parameters:
%
%   parameters.sweep         nuclear frequency sweep width, Hz
%
%   parameters.npoints       number of FID points to be computed
%
%   H  - Hamiltonian matrix, received from context function
%
%   R  - relaxation superoperator, received from context function
%
%   K  - kinetics superoperator, received from context function
%
% Outputs:
%
%   fid   - free induction decay whose Fourier transform 
%           approximates a CW ENDOR spectrum
%
% Note: this normalised spectrum is independent of concentrations.
%       Each substance contributes trace(Y'*Y)/d to the squared
%       norm of the hyperfine-weighted nuclear operator Y, where
%       d is its Hilbert dimension.
%
% ledwards@cbs.mpg.de
%
% <https://spindynamics.org/wiki/index.php?title=endor_cw.m>

function fid=endor_cw(spin_system,parameters,H,R,K)

% Move into adjoint representation if needed
[spin_system,parameters,H,R,K]=sim2liouv(spin_system,parameters,H,R,K);

% Consistency check
grumble(spin_system,parameters,H,R,K);

% Compose Liouvillian
L=H+1i*R+1i*K;
        
% Nuclear pulse operator
Sp=operator(spin_system,'L+','nuclei'); Sy=(Sp-Sp')/2i;

% Weight the nuclear Lz operators by the isotropic hyperfine couplings
probe=zeros([size(L,1) 1],'like',1i);
pairs=spin_system.inter.coupling.matrix;
amplitudes=sparse(cell2mat(pairs(:,1)),cell2mat(pairs(:,2)),...
                  cellfun(@(x)trace(x)/3,pairs(:,3)),spin_system.comp.nspins,spin_system.comp.nspins);
amplitudes=amplitudes+amplitudes.';
electrons=cellfun(@(x)strncmp(x,'E',1),spin_system.comp.isotopes);
for n=find(electrons)
    for k=find((amplitudes(n,:)~=0)&(~electrons))
        probe=probe+abs(amplitudes(n,k))*coil_state(spin_system,{'Lz'},{k});
    end
end

% Convert the probe to a unit-concentration density and normalise globally
if strcmp(spin_system.bas.formalism,'zeeman-liouv')
    rho=probe./repelem(sqrt(spin_system.bas.nstates),spin_system.bas.nstates,1);
else
    rho=probe;
end
rho=rho/sqrt(real(probe'*rho));

% Detect the nuclei
coil=coil_state(spin_system,'L+','nuclei');
        
% Evolution time step
timestep=1/parameters.sweep;

% Pulse the nuclei
rho=step(spin_system,Sy,rho,pi/2);

% Acquire on the nuclei
fid=evolution(spin_system,L,coil,rho,timestep,parameters.npoints-1,'observable');

% Frequency symmetrisation
fid=real(fid);

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'zeeman-liouv','sphten-liouv'})
    error('this function is only available for sphten-liouv and zeeman-liouv formalisms.');
end
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||(~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if (~all(size(H)==size(R)))||(~all(size(R)==size(K)))
    error('H, R and K matrices must have the same dimension.');
end
if ~isfield(parameters,'sweep')
    error('endor_cw: sweep width should be specified in parameters.sweep variable.');
elseif numel(parameters.sweep)~=1
    error('endor_cw: parameters.sweep array should have exactly one element.');
end
if ~isfield(parameters,'npoints')
    error('endor_cw: number of points should be specified in parameters.npoints variable.');
elseif numel(parameters.npoints)~=1
    error('endor_cw: parameters.npoints array should have exactly one element.');
end
end

% It was the greatest sensation of existence: 
% not to trust, but to know.
%
% Ayn Rand, "Atlas Shrugged"

