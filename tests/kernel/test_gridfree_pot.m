% Test: kernel/gridfree_potential | Orienting potential in gridfree
% Checks potential validation, diffusion and the equilibrium state.
%
% Syntax:
%
%                   result=test_gridfree_pot()
%
% Outputs:
%
%     result  - regression test result and diagnostics
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=test_gridfree_pot.m>

function result=test_gridfree_pot()

% Announce the test target
fprintf('TESTING: Orienting potential in gridfree\n');

% Initialise the result
result=new_test_result('kernel/gridfree_potential','Orienting potential in gridfree',...
                       'gridfree() must build a valid potential-symmetrised operator and equilibrium state.');

% Build a one-electron system with an anisotropic g-tensor
sys.magnet=0.3357;
sys.isotopes={'E'};
sys.output='hush';
inter.zeeman.eigs={[2.0097 2.0064 2.0022]};
inter.zeeman.euler={[0 0 0]};
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Set baseline parameters
parameters.spins={'E'};
parameters.rho0=state(spin_system,'L+','E');
parameters.coil=state(spin_system,'L+','E');
parameters.tau_c=1e-8;
parameters.max_rank=6;
parameters.director_tilt=0;

% Check the validation errors
good=struct('L',2,'K',0,'c',1);
bad_pots={struct('L',3,'K',0,'c',1),struct('L',2,'K',1,'c',1),...
          struct('L',2,'K',4,'c',1),struct('L',2,'K',-2,'c',1),...
          struct('L',0,'K',0,'c',1),struct('L',2,'K',0,'c',1i),...
          struct('L',2,'K',0,'c',Inf),struct('L',2,'K',0),...
          struct('L',2,'K',0,'c',1,'d',1),{good,good},{1},...
          struct('L',[2 4],'K',0,'c',1)};
for n=1:numel(bad_pots)

    % Check rejection by the public context
    bad_pars=parameters;
    bad_pars.potential=bad_pots{n};
    try
        gridfree(spin_system,@capture_fn,bad_pars,'esr');
        caught=false;
    catch
        caught=true;
    end
    result=test_true(result,['potential validation error ' num2str(n)],caught,...
                     'inadmissible potential specifications must be rejected');

end

% Check the required companion fields
bad_pars=parameters;
bad_pars.potential=good;
bad_pars=rmfield(bad_pars,'tau_c');
try
    gridfree(spin_system,@capture_fn,bad_pars,'esr');
    caught=false;
catch
    caught=true;
end
result=test_true(result,'potential without tau_c',caught,...
                 'a potential without a correlation time must be rejected');
bad_pars=parameters;
bad_pars.potential=good;
bad_pars=rmfield(bad_pars,'director_tilt');
try
    gridfree(spin_system,@capture_fn,bad_pars,'esr');
    caught=false;
catch
    caught=true;
end
result=test_true(result,'potential without director_tilt',caught,...
                 'a potential without a director tilt must be rejected');
for bad_tilt={NaN,-0.1,4,1i,[0.1 0.2],'a'}

    % Check rejection by the public context
    bad_pars=parameters;
    bad_pars.potential=good;
    bad_pars.director_tilt=bad_tilt{1};
    try
        gridfree(spin_system,@capture_fn,bad_pars,'esr');
        caught=false;
    catch
        caught=true;
    end
    result=test_true(result,'inadmissible director_tilt',caught,...
                     'a director tilt outside [0,pi] or not a real scalar must be rejected');

end

% Check the required companion fields
bad_pars=parameters;
try
    gridfree(spin_system,@capture_fn,bad_pars,'esr');
    caught=false;
catch
    caught=true;
end
result=test_true(result,'director_tilt without potential',caught,...
                 'a director tilt without a potential must be rejected');
bad_pars=parameters;
bad_pars.potential=good;
bad_pars.rate=1e3;
try
    gridfree(spin_system,@capture_fn,bad_pars,'esr');
    caught=false;
catch
    caught=true;
end
result=test_true(result,'potential with sample spinning',caught,...
                 'a potential combined with sample spinning must be rejected');

% Reject an under-resolved lowest mode before dividing by its vanishing overlap
bad_pars=parameters;
bad_pars.max_rank=1;
bad_pars.potential=struct('L',2,'K',0,'c',3);
try
    gridfree(spin_system,@capture_fn,bad_pars,'esr');
    caught=false;
catch err
    caught=strcmp(err.identifier,'Spinach:gridfree:equilibrium');
end
result=test_true(result,'unresolved equilibrium',caught,...
                 'a mode orthogonal to the constant must not be used to initialise the state');

% Build the operator and the state for a potential given as a cell array
parameters.potential={struct('L',2,'K',0,'c',1.5)};
answer=gridfree(spin_system,@capture_fn,parameters,'esr');
spc_dim=answer.spc_dim;
spn_dim=answer.spn_dim;
spc_idx=(0:(spc_dim-1))*spn_dim+1;
rd_op=-answer.R(spc_idx,spc_idx);
nz_idx=find(parameters.rho0,1);
psi_zero=full(answer.rho0((0:(spc_dim-1))*spn_dim+nz_idx))/parameters.rho0(nz_idx);
[~,~,~,~,space_basis]=sle_operators(parameters.max_rank,2);

% An integer coefficient must not round a fractional neighbour
mixed=parameters;
mixed.potential={struct('L',2,'K',0,'c',1),struct('L',2,'K',2,'c',0.2)};
reference=gridfree(spin_system,@capture_fn,mixed,'esr');
mixed.potential{1}.c=ones(1,'uint8');
observed=gridfree(spin_system,@capture_fn,mixed,'esr');
result=test_close(result,'mixed potential strengths',norm(observed.R-reference.R,1),0,0,0,...
                  'an integer strength must not round the other coefficients');

% Check Hermiticity of the spatial operator
herm_err=norm(rd_op-rd_op',1)/norm(rd_op,1);
fprintf('spatial operator Hermiticity error %.3e\n',herm_err);
result=test_close(result,'operator Hermiticity',herm_err,0,1e-12,0,...
                  'the symmetrised diffusion operator must be Hermitian');

% Check positive semidefiniteness block by block in the lab projection
min_eig=Inf;
for m=-parameters.max_rank:parameters.max_rank
    blk_idx=find(space_basis(:,2)==m);
    blk=full(rd_op(blk_idx,blk_idx));
    min_eig=min(min_eig,min(eig((blk+blk')/2)));
end
fprintf('smallest eigenvalue of the spatial operator %.3e\n',min_eig);
result=test_true(result,'operator positive semidefinite',min_eig>-1e-6,...
                 'the diffusion operator must have no negative eigenvalues');

% Check the state normalisation, the sign convention, and the residual
fprintf('norm of psi0 %.15f, |0,0,0> component %.6f%+.3ei\n',norm(psi_zero,2),real(psi_zero(1)),imag(psi_zero(1)));
result=test_close(result,'psi0 norm',norm(psi_zero,2),1,1e-12,0,'the state must be normalised');
result=test_true(result,'psi0 sign',(abs(imag(psi_zero(1)))<1e-14)&&(real(psi_zero(1))>0),...
                 'the |0,0,0> component must be real and positive');
residual=real(psi_zero'*rd_op*psi_zero);
fprintf('psi0 expectation value of the operator %.3e\n',residual);
result=test_true(result,'psi0 lowest eigenvalue',residual<1e-5/parameters.tau_c,...
                 'the equilibrium state must be annihilated by the operator within truncation error');

% Compare the state with the quadrature projection of exp(-u/2)
[cos_nodes,cos_wts]=gauss_leg(40);
psi_quad=zeros(spc_dim,1);
for ten_rank=0:2:parameters.max_rank

    % Project the axial distribution onto this rank
    wig_vals=zeros(size(cos_nodes));
    for n=1:numel(cos_nodes)
        wig=wigner(ten_rank,0,acos(cos_nodes(n)),0);
        wig_vals(n)=real(wig(ten_rank+1,ten_rank+1));
    end
    row_idx=ten_rank*(4*ten_rank^2+6*ten_rank+5)/3-0+1;
    psi_quad(row_idx)=sqrt(2*ten_rank+1)*sum(cos_wts.*wig_vals.*exp(1.5*(3*cos_nodes.^2-1)/4));

end
psi_quad=psi_quad/norm(psi_quad,2);
quad_err=norm(psi_zero-psi_quad,2);
fprintf('psi0 against quadrature, max_rank=%d: %.3e\n',parameters.max_rank,quad_err);
result=test_close(result,'psi0 against quadrature',quad_err,0,1e-4,0,...
                  'the state must converge to the projection of the square root of the equilibrium distribution');

end

% Stand-in pulse sequence that returns what gridfree builds
function answer=capture_fn(~,parameters,H,R,K)
answer.H=H;
answer.R=R;
answer.K=K;
answer.rho0=parameters.rho0;
answer.spc_dim=parameters.spc_dim;
answer.spn_dim=parameters.spn_dim;
end

% Gauss-Legendre nodes and weights on [-1,1]
function [nodes,weights]=gauss_leg(npts)
off_diag=(1:(npts-1))./sqrt(4*(1:(npts-1)).^2-1);
[vecs,nodes]=eig(diag(off_diag,1)+diag(off_diag,-1),'vector');
weights=2*(vecs(1,:).^2);
nodes=nodes';
end

