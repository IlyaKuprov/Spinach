% Emulates a strong homospoil pulse - only zero-frequency states with
% respect to the carrier frequencies (chemical shifts are not conside-
% red) survive the process. Syntax:
%
%               rho=homospoil(spin_system,rho,zqc_flag)
%
% Parameters:
%
%         rho - a state vector or a horizontal stack thereof
%
%    zqc_flag - a flag controlling the fate of zero-quantum 
%               coherences. If set to 'keep', causes ZQCs to
%               survive the process, approximating experimen-
%               tal behaviour. If set to 'destroy', wipes the
%               zero-quantum coherences - only the longitudi-
%               nal states survive the process. 
%
%               The flag is ignored in zeeman-hilb and zeeman-
%               liouv formalisms, where the effect is always
%               to destroy everything except the diagonal of
%               the density matrix.
%
% Outputs:
%
%        rho  - the state vector(s) with only the longitudi-
%               nal or only the zero-quantum states kept
%
% Note: this function requires sphten-liouv, zeeman-liouv, or zeeman-
%       hilb formalism; Fokker-Planck direct products are supported
%       in the Liouville space formalisms.
%
% Note: this is a purely mathematical filter that only mimics - in an
%       idealised way - the effect of a real homospoil pulse. Essenti-
%       ally, it searches the density matrix for any transverse state
%       populations and zeroes them out. If the flag is set, zero-qua-
%       ntum coherences are also erased.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=homospoil.m>

function rho=homospoil(spin_system,rho,zqc_flag)

% Check consistency
grumble(spin_system,rho,zqc_flag);

% In Hilbert space, only keep the diagonal
if strcmp(spin_system.bas.formalism,'zeeman-hilb')

    % Keep only the diagonal of the density matrix
    dim=size(rho,1); rhod=diag(rho);
    rho=spdiags(rhod,0,dim,dim); return;

end

% In Zeeman basis of Liouville space, keep the spin-space diagonal of every folded block
if strcmp(spin_system.bas.formalism,'zeeman-liouv')

    % Identify the spin-space diagonal in every spatial block
    spn_dim=spin_system.bas.offsets(end); spc_dim=numel(rho)/spn_dim;
    problem_dims=size(rho); rho=reshape(rho,[spn_dim spc_dim]);
    hdim=sqrt(spn_dim); offdiag_mask=true(spn_dim,1);
    offdiag_mask(1:(hdim+1):spn_dim)=false;
    rho(offdiag_mask,:)=0; rho=reshape(rho,problem_dims); return;

end

% Store dimension statistics
spn_dim=spin_system.bas.offsets(end);
spc_dim=numel(rho)/spn_dim;
problem_dims=size(rho);

% Fold indirect dimensions
rho=reshape(rho,[spn_dim spc_dim]);

% Filter each substance using its local projection quantum numbers
for n=1:spin_system.bas.nsubst
    [~,M]=lin2lm(spin_system.bas.basis{n});
    switch zqc_flag
        case 'keep'
            frequencies=spin_system.inter.basefrqs(1,spin_system.chem.parts{n});
            wipe=abs(sum(M.*frequencies,2))>1e-6;
        case 'destroy'
            wipe=sum(abs(M),2)>0;
    end
    rho(spin_system.bas.offsets(n)+find(wipe),:)=0;
end

% Unfold indirect dimensions
rho=reshape(rho,problem_dims);

% Report overly destructive calls
if norm(rho,1)<1e-10
    report(spin_system,'WARNING - all magnetization appears to have been destroyed by this call.');
end

end

% Consistency enforcement
function grumble(spin_system,rho,zqc_flag)
if (~strcmp(spin_system.bas.formalism,'sphten-liouv'))&&(spin_system.bas.nsubst>1)
    error('Spinach:homospoil:segmentedZeeman',...
          'multi-substance Zeeman homospoil filtering is not yet supported.');
end
if ~isnumeric(rho)
    error('the state vector(s) must be numeric.');
end
if ~ischar(zqc_flag)
    error('zqc_flag parameter must be a character string.');
end
if ~ismember(zqc_flag,{'keep','destroy'})
    error('the available values for zqc_flag are ''keep'' and ''destroy''.');
end
end

% Rocket science has been mythologized all out of proportion to
% its true difficulty.
%
% John Carmack

