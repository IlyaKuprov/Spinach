% Test: kernel/sle_xlk | Orienting potential coefficients
% Checks the Wigner coefficients by quadrature and the zero mode.
%
% Syntax:
%
%                   result=test_sle_xlk()
%
% Outputs:
%
%     result  - regression test result and diagnostics
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=test_sle_xlk.m>

function result=test_sle_xlk()

% Announce the test target
fprintf('TESTING: Orienting potential coefficients\n');

% Initialise the result
result=new_test_result('kernel/sle_xlk','Orienting potential coefficients',...
                       'sle_xlk() must reproduce the projection of the symmetrised diffusion potential term.');

% Isolate the coefficient and Wigner tables beside a private copy of the kernel
cache_dir=tempname;
[created,msg]=mkdir(cache_dir);
if ~created||~isempty(msg)
    error('could not create a private SLE cache: %s',msg);
end
start_dir=pwd;
cleanup=onCleanup(@()restore_dir(start_dir,cache_dir));
copyfile(which('sle_xlk'),cache_dir);
cd(cache_dir);
if ~strcmp(which('sle_xlk'),fullfile(pwd,'sle_xlk.m'))
    error('the private copy of sle_xlk is not active.');
end

% Define a non-diagonal diffusion tensor
dten_full=[1.0 0.3 0.2; 0.3 0.8 -0.25; 0.2 -0.25 1.5];

% Define the test cases
cases(1).pot_rank=2;         cases(1).pot_proj=0;
cases(1).pot_coef=1.7;       cases(1).tau_c=1/6;
cases(1).name='rank 2, K=0, scalar tau_c';
cases(2).pot_rank=[2 2];     cases(2).pot_proj=[0 2];
cases(2).pot_coef=[1.3 0.6]; cases(2).tau_c=inv(6*dten_full);
cases(2).name='rank 2, K=0 and 2, 3x3 tau_c';
cases(3).pot_rank=[2 2 4 4 4]; cases(3).pot_proj=[0 2 0 2 4];
cases(3).pot_coef=[1.2 -0.7 0.8 0.5 -0.3]; cases(3).tau_c=inv(6*dten_full);
cases(3).name='rank 2 and 4, K=0, 2, 4, 3x3 tau_c';

% Loop over the test cases
for n=1:numel(cases)

    % Get the coefficients from the production code
    pot_order=2*max(cases(n).pot_rank);
    xlk=sle_xlk(pot_order,cases(n).pot_rank,cases(n).pot_proj,...
                cases(n).pot_coef,cases(n).tau_c);

    % Get the coefficients from the quadrature of the independent operator
    if isscalar(cases(n).tau_c)
        dten=eye(3)/(6*cases(n).tau_c);
    else
        dten=inv(6*cases(n).tau_c);
    end
    xlk_ref=quad_xlk(cases(n).pot_rank,cases(n).pot_proj,cases(n).pot_coef,dten,pot_order);

    % Compare the two sets of coefficients
    max_err=0;
    for k=1:numel(xlk)
        max_err=max([max_err; abs(xlk{k}-xlk_ref{k})],[],'includemissing');
    end
    fprintf('sle_xlk vs quadrature, %s: max abs error %.3e\n',cases(n).name,max_err);
    result=test_close(result,['X(L,K) against quadrature, ' cases(n).name],...
                      max_err,0,1e-10,0,...
                      'the coefficients must equal the projection of the independently computed operator');

    % Check the reality condition
    max_real=0;
    for k=1:numel(xlk)
        ten_rank=2*(k-1);
        for m=1:ten_rank
            discrepancy=xlk{k}(ten_rank+1+m)-((-1)^m)*conj(xlk{k}(ten_rank+1-m));
            max_real=max([max_real abs(discrepancy)],[],'includemissing');
        end
    end
    result=test_close(result,['reality condition, ' cases(n).name],max_real,0,1e-14,0,...
                      'W(Omega) is real, therefore X(L,-K)=(-1)^K conj(X(L,K))');

    % Evaluate the zero-eigenvalue condition at three orientations
    max_res=0;
    for angles=[0.4 1.1; 2.3 -0.7; 0.9 2.9]'
        residual=zero_mode(cases(n).pot_rank,cases(n).pot_proj,...
                           cases(n).pot_coef,dten,xlk,angles(1),angles(2));
        max_res=max([max_res residual],[],'includemissing');
    end
    fprintf('annihilation of exp(-u/2), %s: max relative residual %.3e\n',cases(n).name,max_res);
    result=test_close(result,['zero mode, ' cases(n).name],max_res,0,1e-11,0,...
                      'the symmetrised operator must annihilate the square root of the equilibrium distribution');

end

% Recompute the final case in reverse order without reusing its sorted cache key
records=fullfile(cache_dir,'sle_xlk_*.mat');
delete(records);
if ~isempty(dir(records))
    error('could not clear the private SLE coefficient records.');
end
xlk_rev=sle_xlk(pot_order,cases(end).pot_rank(end:-1:1),cases(end).pot_proj(end:-1:1),...
                cases(end).pot_coef(end:-1:1),cases(end).tau_c);
result=test_true(result,'term order independence',isequal(xlk_rev,xlk),...
                 'the potential is a sum, so the listing order must not change the coefficients');

% Integer correlation times must give the same diffusion tensor
integer_time=sle_xlk(4,2,0,0.2,ones(1,'uint32'));
real_time=sle_xlk(4,2,0,0.2,1);
result=test_true(result,'integer correlation time',isequal(integer_time,real_time),...
                 'the inverse correlation time requires fractional arithmetic');

% Integer projection indices must not round the potential in a cache key
weak=sle_xlk(4,2,uint8(0),0.2,0.721);
strong=sle_xlk(4,2,uint8(0),0.3,0.721);
control=sle_xlk(4,2,0,0.3,0.721);
result=test_true(result,'fractional coefficients',~isequal(weak,strong)&&isequal(strong,control),...
                 'different fractional strengths must remain distinct for integer projections');

% Use a distinct potential for the private cache checks
coef=1;
pot_list=[2 0 coef];
cache_file=fullfile(cache_dir,['sle_xlk_' md5_hash({4,pot_list,inv(6*0.7*eye(3))}) '.mat']);

% Compare the computed and reloaded coefficients
xlk_calc=sle_xlk(4,2,0,coef,0.7);
result=test_true(result,'cache record written',isfile(cache_file),...
                 'the first call must store the coefficients in the private cache directory');
xlk_load=sle_xlk(4,2,0,coef,0.7);
result=test_true(result,'cache reload identical',isequal(xlk_calc,xlk_load),...
                 'the coefficients loaded from the cache must be identical to the computed ones');

% Verify a cache hit with an unmistakable marker
xlk=cellfun(@(x)x+1,xlk_calc,'UniformOutput',false);
save(cache_file,'xlk');
xlk_read=sle_xlk(4,2,0,coef,0.7);
result=test_true(result,'cache record is used',isequal(xlk_read,xlk),...
                 'a call with a cache record present must return the record content');

% Recover from an incomplete record
fclose(fopen(cache_file,'w'));
xlk_read=sle_xlk(4,2,0,coef,0.7);
result=test_true(result,'incomplete cache recovery',isequal(xlk_read,xlk_calc),...
                 'an unreadable cache must not change the coefficients');

% Check the validation errors
bad_args={{4,3,0,1,1},{4,2,1,1,1},{4,2,4,1,1},{4,2,-2,1,1},{4,2,0,1i,1},...
          {4,[2 2],[0 0],[1 1],1},{8,2,0,1,1},{4,2,0,1,Inf},{4,2,0,1,-1},{4,2,0,Inf,1},...
          {4,2,0,1,[1 0.1 0; 0.2 1 0; 0 0 1]}};
for n=1:numel(bad_args)
    try
        sle_xlk(bad_args{n}{:});
        caught=false;
    catch
        caught=true;
    end
    result=test_true(result,['validation error ' num2str(n)],caught,...
                     'inadmissible potential specifications must be rejected');
end

end

% Restore function resolution before removing the private cache
function restore_dir(start_dir,cache_dir)
cd(start_dir);
rmdir(cache_dir,'s');
end

% Quadrature projection of the independent operator onto D[L,0,K]
function xlk_ref=quad_xlk(pot_rank,pot_proj,pot_coef,dten,pot_order)

% Get Gauss-Legendre nodes in cos(beta) and uniform nodes in gamma
[cos_nodes,cos_wts]=gauss_leg(14);
gamma_nodes=2*pi*(0:35)/36;

% Preallocate the operator values
w_vals=zeros(numel(cos_nodes),numel(gamma_nodes));

% Evaluate the operator on the grid
for n=1:numel(cos_nodes)
    for k=1:numel(gamma_nodes)
        [~,deriv_1,deriv_2]=rot_derivs(pot_rank,pot_proj,pot_coef,acos(cos_nodes(n)),...
                                       gamma_nodes(k),16,@(x)x);
        w_vals(n,k)=sum(sum(dten.*(deriv_1*deriv_1.'/4+deriv_2/2)));
    end
end

% Project onto the Wigner functions
xlk_ref=cell(1,pot_order/2+1);
for rank_idx=1:numel(xlk_ref)
    ten_rank=2*(rank_idx-1);
    xlk_ref{rank_idx}=zeros(2*ten_rank+1,1);
    for proj=-ten_rank:ten_rank
        total=0;
        for n=1:numel(cos_nodes)
            for k=1:numel(gamma_nodes)
                wig=wigner(ten_rank,0,acos(cos_nodes(n)),gamma_nodes(k));
                total=total+cos_wts(n)*w_vals(n,k)*conj(wig(ten_rank+1,ten_rank+1-proj));
            end
        end
        xlk_ref{rank_idx}(ten_rank+1-proj)=total*(2*ten_rank+1)/(4*pi)*(2*pi/numel(gamma_nodes));
    end
end

end

% Differentiate with respect to body-fixed rotations
function [func_val,deriv_1,deriv_2]=rot_derivs(pot_rank,pot_proj,pot_coef,beta,gamma,ngrid,shape)

% Get the rotation angle grid and the derivative multipliers
theta=2*pi*(0:(ngrid-1))'/ngrid;
freqs=[0:(ngrid/2-1) 0 (-ngrid/2+1):-1]';

% Preallocate the potential on the rotation grid
ro_grid=zeros(3,3,ngrid,ngrid);
ro_zero=0;

% Loop over the potential ranks
for ten_rank=unique(pot_rank)

    % Assemble the coefficient vector with the (L,-K) partners, K descending
    coef_vec=zeros(2*ten_rank+1,1);
    for k=find(pot_rank==ten_rank)
        coef_vec(ten_rank+1-pot_proj(k))=pot_coef(k);
        coef_vec(ten_rank+1+pot_proj(k))=pot_coef(k);
    end

    % Get the M=0 row of the Wigner matrix and the rotation matrices
    wig=wigner(ten_rank,0,beta,gamma);
    wig_row=wig(ten_rank+1,:);
    spin_ops=pauli(2*ten_rank+1);
    gens={full(spin_ops.x),full(spin_ops.y),full(spin_ops.z)};
    rot_mats=cell(3,ngrid);
    for j=1:3
        for m=1:ngrid
            rot_mats{j,m}=expm(-1i*theta(m)*gens{j});
        end
    end

    % Accumulate the potential on the grid of two successive rotations
    ro_zero=ro_zero+wig_row*coef_vec;
    for j=1:3
        for k=1:3
            for m=1:ngrid
                half_row=wig_row*rot_mats{j,m};
                for p=1:ngrid
                    ro_grid(j,k,m,p)=ro_grid(j,k,m,p)+half_row*rot_mats{k,p}*coef_vec;
                end
            end
        end
    end

end

% Apply the function to the potential and differentiate spectrally
func_val=shape(ro_zero);
deriv_1=zeros(3,1);
deriv_2=zeros(3,3);
for j=1:3
    line_vals=shape(squeeze(ro_grid(j,j,:,1)));
    deriv_1(j)=sum(1i*freqs.*fft(line_vals))/ngrid;
    for k=1:3
        plane_vals=shape(squeeze(ro_grid(j,k,:,:)));
        deriv_2(j,k)=sum(sum((1i*freqs)*(1i*freqs).'.*fft2(plane_vals)))/ngrid^2;
    end
end

end

% Residual of the symmetrised diffusion operator acting on exp(-u/2)
function max_res=zero_mode(pot_rank,pot_proj,pot_coef,dten,xlk,beta,gamma)

% Differentiate the square root of the equilibrium distribution
[psi_val,~,deriv_2]=rot_derivs(pot_rank,pot_proj,pot_coef,beta,gamma,128,@(x)exp(x/2));

% Evaluate the potential operator from its Wigner expansion
w_val=0;
for k=1:numel(xlk)
    ten_rank=2*(k-1);
    wig=wigner(ten_rank,0,beta,gamma);
    w_val=w_val+wig(ten_rank+1,:)*xlk{k}(:);
end

% Compute the diffusion term and the residual
diff_val=-sum(sum(dten.*deriv_2));
max_res=abs(diff_val+w_val*psi_val)/max(abs(diff_val),abs(w_val*psi_val));

end

% Gauss-Legendre nodes and weights on [-1,1]
function [nodes,weights]=gauss_leg(npts)
off_diag=(1:(npts-1))./sqrt(4*(1:(npts-1)).^2-1);
[vecs,nodes]=eig(diag(off_diag,1)+diag(off_diag,-1),'vector');
weights=2*(vecs(1,:).^2);
nodes=nodes';
end

