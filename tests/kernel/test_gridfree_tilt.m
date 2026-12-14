% Test: kernel/gridfree_tilt | Tilted director in gridfree
% Tests the director tilt of the orienting potential in the SLE context.
% Syntax:
%
%                       result=test_gridfree_tilt()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test builds the spatial operator and the equilibrium state with a
% tilted director and compares them with brute-force quadrature over
% an Euler angle grid, where the director frame is related to the lab
% frame by cartesian rotation matrices and the Euler angles of the mo-
% lecular frame in the director frame are extracted from the product.
% The tilt-dependent part of the operator (the difference between the
% tilted and untilted operators, which does not contain diffusion) and
% the equilibrium state are checked, together with the independence of
% the equilibrium state of the tilt for a zero potential.
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=test_gridfree_tilt.m>

function result=test_gridfree_tilt()

% Announce the test target
fprintf('TESTING: Tilted director in gridfree\n');

% Initialise the result
result=new_test_result('kernel/gridfree_tilt','Tilted director in gridfree',...
                       'gridfree() must build the tilted potential operator and state as the quadrature says.');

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

% Set parameters, with a potential that has a rhombic term
parameters.spins={'E'};
parameters.rho0=state(spin_system,'L+','E');
parameters.coil=state(spin_system,'L+','E');
parameters.tau_c=1e-8;
parameters.max_rank=4;
parameters.potential={struct('L',2,'K',0,'c',1.2),struct('L',2,'K',2,'c',0.5)};
tilt=0.9;

% Build the operators and the states with and without the tilt
parameters.director_tilt=0;
answer_0=gridfree(spin_system,@capture_fn,parameters,'esr');
parameters.director_tilt=tilt;
answer_t=gridfree(spin_system,@capture_fn,parameters,'esr');
spc_dim=answer_t.spc_dim;
spn_dim=answer_t.spn_dim;
spc_idx=(0:(spc_dim-1))*spn_dim+1;
nz_idx=find(parameters.rho0,1);
rd_0=-answer_0.R(spc_idx,spc_idx);
rd_t=-answer_t.R(spc_idx,spc_idx);
psi_t=full(answer_t.rho0((0:(spc_dim-1))*spn_dim+nz_idx))/parameters.rho0(nz_idx);
[~,~,~,~,space_basis]=sle_operators(parameters.max_rank,2);

% Get the potential coefficients of the diffusion operator
xlk=sle_xlk(4,[2 2],[0 2],[1.2 0.5],parameters.tau_c);

% Get the quadrature grid
[cos_nodes,cos_wts]=gauss_leg(12);
alpha_nodes=2*pi*(0:19)/20;
gamma_nodes=2*pi*(0:19)/20;
rot_ld=[cos(tilt) 0 sin(tilt); 0 1 0; -sin(tilt) 0 cos(tilt)];
npts=numel(cos_nodes)*numel(alpha_nodes)*numel(gamma_nodes);
basis_vals=zeros(npts,spc_dim);
w_tilt=zeros(npts,1);
w_zero=zeros(npts,1);
ro_tilt=zeros(npts,1);
weights=zeros(npts,1);

% Loop over the grid
pt=0;
for n=1:numel(cos_nodes)

    % Integrate over the lab azimuth
    for a=1:numel(alpha_nodes)

        % Integrate over the molecular azimuth
        for g=1:numel(gamma_nodes)

            % Weight this orientation in the lab frame
            pt=pt+1;
            beta=acos(cos_nodes(n));
            weights(pt)=cos_wts(n)*(2*pi/numel(alpha_nodes))*(2*pi/numel(gamma_nodes));

            % Get the basis functions at the molecular orientation in the lab frame
            for rank_idx=0:4
                wig=wigner(rank_idx,alpha_nodes(a),beta,gamma_nodes(g));
                for row=find(space_basis(:,1)==rank_idx)'
                    basis_vals(pt,row)=sqrt((2*rank_idx+1)/(8*pi^2))*wig(rank_idx+1-space_basis(row,2),rank_idx+1-space_basis(row,3));
                end
            end

            % Get the Euler angles of the molecular frame in the director frame
            rot_lm=rz(alpha_nodes(a))*ry(beta)*rz(gamma_nodes(g));
            rot_dm=rot_ld'*rot_lm;
            beta_d=acos(rot_dm(3,3));
            alpha_d=atan2(rot_dm(2,3),rot_dm(1,3));
            gamma_d=atan2(rot_dm(3,2),-rot_dm(3,1));

            % Evaluate the operator and the potential in the director frame and in the lab frame
            w_tilt(pt)=w_func(xlk,0,alpha_d,beta_d,gamma_d);
            w_zero(pt)=w_func(xlk,0,alpha_nodes(a),beta,gamma_nodes(g));
            ro_tilt(pt)=ro_func([2 2],[0 2],[1.2 0.5],alpha_d,beta_d,gamma_d);

        end

    end

end

% Project the tilt-dependent part of the operator onto the basis
quad_diff=basis_vals'*((weights.*(w_tilt-w_zero)).*basis_vals);
quad_diff=conj(quad_diff);
code_diff=rd_t-rd_0;
diff_err=norm(code_diff-quad_diff,1)/norm(quad_diff,1);
fprintf('tilt-dependent operator against quadrature: relative error %.3e\n',diff_err);
result=test_close(result,'tilted operator against quadrature',diff_err,0,1e-10,0,...
                  'the tilt-dependent part of the operator must equal the quadrature projection');

% Project the square root of the equilibrium distribution onto the basis
psi_quad=conj(basis_vals)'*(weights.*exp(ro_tilt/2));
psi_quad=psi_quad/norm(psi_quad,2);
psi_err=norm(psi_t-psi_quad,2);
fprintf('tilted state against quadrature: error %.3e\n',psi_err);
result=test_close(result,'tilted state against quadrature',psi_err,0,1e-3,0,...
                  'the state must converge to the projection of the square root of the equilibrium distribution');

% Check the residual of the tilted operator on the tilted state
residual=norm(rd_t*psi_t,2);
fprintf('tilted operator acting on the tilted state: %.3e (untilted: %.3e)\n',residual,norm(rd_0*full(answer_0.rho0((0:(spc_dim-1))*spn_dim+nz_idx))/parameters.rho0(nz_idx),2));
result=test_true(result,'tilted state is the zero mode',residual<1e-4/parameters.tau_c,...
                 'the tilted operator must annihilate the tilted state within truncation error');

% Check Hermiticity of the tilted operator
herm_err=norm(rd_t-rd_t',1)/norm(rd_t,1);
result=test_close(result,'tilted operator Hermiticity',herm_err,0,1e-12,0,'the tilted operator must be Hermitian');

% Check that the tilted state is the lowest eigenvector of the complete tilted operator
[eig_vecs,eig_vals]=eig(full((rd_t+rd_t')/2),'vector');
[~,low_idx]=min(eig_vals);
eig_vec=eig_vecs(:,low_idx)*conj(eig_vecs(1,low_idx))/abs(eig_vecs(1,low_idx));
result=test_close(result,'tilted state is the lowest eigenvector',norm(psi_t-eig_vec,2),0,1e-10,0,...
                  'the tilted state must be the lowest eigenvector of the tilted operator');

% Check that zero potential gives a state that does not depend on the tilt
parameters.potential={struct('L',2,'K',0,'c',0)};
answer_z=gridfree(spin_system,@capture_fn,parameters,'esr');
psi_z=full(answer_z.rho0((0:(spc_dim-1))*spn_dim+nz_idx))/parameters.rho0(nz_idx);
unit_vec=zeros(spc_dim,1);
unit_vec(1)=1;
result=test_close(result,'zero potential state',norm(psi_z-unit_vec,2),0,1e-12,0,...
                  'a zero potential must give the |0,0,0> state at any tilt');

end

% Rotation about the Z axis
function rot=rz(angle)
rot=[cos(angle) -sin(angle) 0; sin(angle) cos(angle) 0; 0 0 1];
end

% Rotation about the Y axis
function rot=ry(angle)
rot=[cos(angle) 0 sin(angle); 0 1 0; -sin(angle) 0 cos(angle)];
end

% Operator W as the sum of the coefficients times Wigner functions D[L,0,K]
function w_val=w_func(xlk,~,alpha,beta,gamma)
w_val=0;
for n=1:numel(xlk)
    ten_rank=2*(n-1);
    wig=wigner(ten_rank,alpha,beta,gamma);
    w_val=w_val+wig(ten_rank+1,:)*xlk{n}(:);
end
w_val=real(w_val);
end

% Reduced potential, minus u/kT, with the partners of the K>0 terms
function ro_val=ro_func(pot_rank,pot_proj,pot_coef,alpha,beta,gamma)
ro_val=0;
for n=1:numel(pot_rank)
    wig=wigner(pot_rank(n),alpha,beta,gamma);
    ro_val=ro_val+pot_coef(n)*wig(pot_rank(n)+1,pot_rank(n)+1-pot_proj(n));
    if pot_proj(n)>0
        ro_val=ro_val+pot_coef(n)*wig(pot_rank(n)+1,pot_rank(n)+1+pot_proj(n));
    end
end
ro_val=real(ro_val);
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
weights=weights';
end

