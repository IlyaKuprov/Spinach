% Fokker-Planck magic angle spinning and SLE context. Generates a Liouvil-
% lian superoperator and passes it on to the pulse sequence function, which
% should be supplied as a handle. Syntax:
%
%    answer=gridfree(spin_system,pulse_sequence,parameters,assumptions)
%
% Parameters:
%
%    pulse_sequence - a function handle to one of the pulse sequences
%                     located in the experiments directory
%
%    assumptions    - is a string that would be passed to assume.m 
%                     when the Hamiltonian is built
%
%    parameters     - a structure with the following subfields:
%
%         .rate     - spinning rate in Hz. Positive numbers
%                     for JEOL, negative for Varian and Bruker
%                     due to different rotation directions.
%
%         .axis     - spinning axis, given as a normalized
%                     3-element vector
%
%         .spins    - a cell array giving the spins that 
%                     the pulse sequence involves, e.g. 
%                     {'1H','13C'}
%
%         .offset   - a cell array giving transmitter off-
%                     sets in Hz on each of the spins listed
%                     in parameters.spins array
%
%         .max_rank - maximum D-function rank to retain in
%                     the solution (increase till conver-
%                     gence is achieved, approximately
%                     equal to the number of spinning si-
%                     debands in the spectrum)
%
%         .tau_c   - correlation times (in seconds) for rotational
%                    diffusion. Single number for isotropic rotati-
%                    onal diffusion, and a symmetric positive defi-
%                    nite 3x3 correlation time tensor for anisotro-
%                    pic rotational diffusion; the rotational dif-
%                    fusion tensor is inv(6*tau_c).
%
%         .potential - optional orienting (ordering) potential, a struc-
%                    ture array or a cell array of structures, each
%                    with three fields: L (even integer, at least 2),
%                    K (even integer, 0<=K<=L), and c (real finite
%                    number, dimensionless coefficient c(L,K)). The
%                    reduced potential in the molecular frame is
%
%                      u(Omega)/kT=-sum[c(L,K)*D(L,0,K)(Omega)]
%
%                    where Omega are the Euler angles of the rotation
%                    from the molecular frame into the lab frame, the
%                    director (the axis of the potential) makes the
%                    angle parameters.director_tilt with the magnetic
%                    field (lab frame Z axis), D(L,M,N)
%                    are Wigner functions of the same convention as the
%                    spatial basis of sle_operators.m (M is the lab
%                    frame index and N is the molecular frame index),
%                    and the sum runs over all listed terms and, for
%                    K>0, over their partners (L,-K) with c(L,-K)=c(L,K)
%                    - the potential is real and the equilibrium orien-
%                    tation distribution is proportional to exp(-u/kT).
%                    This is the convention of Potential.cpp in Orthos,
%                    a positive c(2,0) orients the molecular Z axis
%                    along the director. Each (L,K) pair may be speci-
%                    fied only once. Requires parameters.tau_c and
%                    parameters.director_tilt, and cannot be combined
%                    with non-zero parameters.rate.
%
%  .director_tilt - angle psi (radians, 0<=psi<=pi) between the di-
%                    rector of the potential and the magnetic field,
%                    required when parameters.potential is present and
%                    not allowed otherwise. The director frame is ob-
%                    tained from the lab frame by a rotation through
%                    psi about the lab Y axis; only psi has a physical
%                    meaning, because the azimuth of the director
%                    around the field and its rotation around its own
%                    axis do not change the spectrum. Potentials with
%                    even L give identical spectra for psi and pi-psi.
%                    In the lab frame basis the potential and the dif-
%                    fusion operator terms W(Omega) are expanded in
%                    D(L,M,K) with coefficients X(L,K)*d(L,0,M)(-psi),
%                    where X(L,K) from sle_xlk.m do not depend on psi
%                    and are cached once for all tilt angles. The
%                    equilibrium state is the one computed for psi=0
%                    rotated in the same way. This is a single direc-
%                    tor orientation; averaging over a distribution
%                    of director orientations is not performed.
%
%         .add_terms - optional cell array of two-element cell ar-
%                    rays {c,A}; each term c*A is added to the iso-
%                    tropic spin Hamiltonian after the frequency
%                    offsets have been applied
%
%         .*       - additional subfields may be required by your
%                    pulse sequence - check its documentation page 
%
% The parameters structure is passed to the pulse sequence with the follo-
% wing additional parameters set:
%
%   parameters.spc_dim  - matrix dimension for the spatial
%                         dynamics subspace
%
%   parameters.spn_dim  - matrix dimension for the spin 
%                         dynamics subspace
%
% Outputs:
%
%     this context function returns the powder average of whatever it 
%     is that the pulse sequence returns
%
% Note: when parameters.potential is present, the rotational diffusion
%       tensor inv(6*tau_c) is defined in the molecular frame, the same
%       frame as the potential and the spin interaction tensors, and the
%       diffusion operator is built from the body-fixed rotation genera-
%       tors (acting on the molecular frame index N of the Wigner func-
%       tions, obtained from the lab frame ones by swapping M and N). The
%       Fokker-Planck operator is symmetrised with respect to the equili-
%       brium distribution exp(-u/kT) (Freed's form, as in Orthos): the
%       state is replaced by its ratio to sqrt(P0) and the diffusion ope-
%       rator acquires a multiplicative term W(Omega), expanded in D(L,0,K)
%       with even L up to 2*max(L) by sle_xlk.m. The operator has the
%       form Rd+W with Hermitian Rd and W (the product of Wigner func-
%       tions that makes W is computed from Wigner 3j symbols, which are
%       tabulated once per order and kept in kernel/cache). The initial
%       state and the detection state are rho0 (x) psi0 and coil (x) psi0,
%       where psi0=sqrt(P0), normalised to unity, is taken as the lowest
%       eigenvector of the zero lab projection block of the spatial ope-
%       rator for a director along the field, with its |0,0,0> compo-
%       nent made real and positive, rotated into the tilted director
%       frame (the L-truncated basis is invariant under such rotations,
%       so this is also the lowest eigenvector of the tilted operator). Its
%       eigenvalue is zero in a complete basis; its value and the value of
%       the next eigenvalue are reported, and a warning is issued if the
%       lowest one is larger than 1e-6 of the next one. Without a poten-
%       tial the state is |0,0,0> and nothing changes.
%
% Note: with a potential, sle_operators.m is called with the interaction
%       ranks plus all even ranks up to 2*max(L), the coefficients of W
%       are cached by sle_xlk.m in kernel/cache (the files
%       sle_xlk_<hash>.mat, where the hash covers the potential, the dif-
%       fusion tensor, and the order; the files sle_3j_order_<n>.mat con-
%       tain the 3j tables), and wipe_cache.m does not touch them.
%
% Note: the existing diffusion code for parameters.tau_c without a poten-
%       tial is unchanged and acts on the lab frame index M of the Wigner
%       functions - for a non-isotropic tensor this is not the same as
%       body-fixed diffusion (see above).
%
% Note: the choice of the Wigner D function rank truncation level depends on
%       on the spinning rate (the slower the spinning, the greater ranks are
%       required). 
%
% Note: rotational correlation times for SLE go into parameters.tau_c, not
%       inter.tau_c (the latter is only used by the Redfield theory module).
%
% Note: the state projector assumes a powder -- single crystal MAS is not
%       currently supported.
%
% Note: perturbative corrections to the rotating frame transformation are 
%       not supported - use singlerot.m if you need them.
%
% State-dependent reaction records require a custom pulse sequence using
% step/iserstep; this context accepts only static kinetics matrices.
%
% ilya.kuprov@weizmann.ac.il
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=gridfree.m>

function answer=gridfree(spin_system,pulse_sequence,parameters,assumptions)

% Show the banner
banner(spin_system,'sequence_banner'); 

% Set common defaults
parameters=defaults(spin_system,parameters);

% Check consistency
grumble(spin_system,pulse_sequence,parameters,assumptions);

% Report to the user
report(spin_system,'building the Liouvillian...');

% Set the assumptions
spin_system=assume(spin_system,assumptions);

% Get the Hamiltonian
[H,Q]=hamiltonian(spin_system);

% Detect non-empty spherical ranks
int_ranks=[];
for r=1:numel(Q)
    if any(cellfun(@nnz,Q{r}),'all')
        int_ranks=[int_ranks r]; %#ok<AGROW>
    end
end
report(spin_system,['non-empty spherical ranks in Q: ' num2str(int_ranks)]);

% Warn about spatially truncated interaction ranks
if any(int_ranks>parameters.max_rank)
    report(spin_system,'WARNING - max_rank is below an interaction rank, its anisotropy is truncated.');
end

% Get the orienting potential terms and the spatial ranks that they need
if isfield(parameters,'potential')

    % Get the potential terms as a structure array
    if iscell(parameters.potential)
        pot_terms=[parameters.potential{:}];
    else
        pot_terms=parameters.potential;
    end

    % Get the ranks, projections, and coefficients of the terms
    pot_terms=reshape(pot_terms,1,[]);
    pot_rank=arrayfun(@(t)double(t.L),pot_terms);
    pot_proj=arrayfun(@(t)double(t.K),pot_terms);
    pot_coef=arrayfun(@(t)double(t.c),pot_terms);

    % Add the even ranks up to twice the highest potential rank
    pot_order=2*max(pot_rank);
    spc_ranks=unique([int_ranks 2:2:pot_order]);
    report(spin_system,['orienting potential present, highest 3j rank: ' num2str(pot_order)]);

else

    % Only the interaction ranks are needed
    spc_ranks=int_ranks;

end

% Get spatial operators
[Lx,Ly,Lz,D,space_basis]=sle_operators(parameters.max_rank,spc_ranks);

% Apply offsets
H=frqoffset(spin_system,H,parameters);

% Add user-specified operators
if isfield(parameters,'add_terms')
    for n=1:numel(parameters.add_terms)
        H=H+parameters.add_terms{n}{1}*...
            parameters.add_terms{n}{2};
    end
end

% Compute isotropic thermal equilibrium
if ismember('iso_eq',parameters.needs)
    report(spin_system,'WARNING - thermal equilibrium uses the isotropic Hamitonian.');
    if isfield(parameters,'rho0')
        report(spin_system,'WARNING - user-specified initial condition has been ignored.');
    end
    parameters.rho0=equilibrium(spin_system,hamiltonian(assume(spin_system,'labframe'),'left'));
end

% Get relaxation and kinetics
R=relaxation(spin_system); 
K=kinetics(spin_system);

% Reject state-dependent chemistry before static generator assembly
if isa(K,'function_handle')
    error('Spinach:gridfree:stateDependentKinetics',...
          ['state-dependent reaction records are not supported by gridfree; ' ...
           'use a custom pulse sequence with step/iserstep, as in ' ...
           'examples/kinetics/nonlinear/bimolecular_closures.m or ' ...
           'examples/microfluidics/reacting_flow_nmr.m.']);
end

% Get problem dimensions
spc_dim=size(Lx,1); parameters.spc_dim=spc_dim;
spn_dim=size(H,1);  parameters.spn_dim=spn_dim;

% Inform the user
report(spin_system,['spin space problem dimension    ' num2str(spn_dim)]);
report(spin_system,['lab space space dimension       ' num2str(spc_dim)]);
report(spin_system,['Fokker-Planck problem dimension ' num2str(spn_dim*spc_dim)]);

% Project isotropic parts
H=polyadic({{speye(spc_dim),H}});
R=polyadic({{speye(spc_dim),R}});
K=polyadic({{speye(spc_dim),K}});

% Add anisotropic parts of every non-empty rank
for r=int_ranks
    for k=1:(2*r+1)
        for m=1:(2*r+1)
            H=H+polyadic({{D{r}{k,m},Q{r}{k,m}}});
        end
    end
end

% Rotation operator
if isfield(parameters,'rate')&&abs(parameters.rate)>0

    % Normalize axis vector
    spinning_axis=parameters.axis/norm(parameters.axis,2);
    
    % Report to the user
    report(spin_system,['spinning axis ort: ' num2str(spinning_axis)]);
    report(spin_system,['spinning rate: ' num2str(parameters.rate) ' Hz']);
    
    % Build rotation operator
    Hr=2*pi*parameters.rate*(spinning_axis(1)*Lx+spinning_axis(2)*Ly+spinning_axis(3)*Lz);
   
    % Add rotation operator
    H=H+polyadic({{Hr,speye(spn_dim)}});

end

% Diffusion operator
if isfield(parameters,'tau_c')
    
    % Build diffusion operator
    if isfield(parameters,'potential')

        % Get the rotation generators of the molecular frame by swapping the lab and molecular projection indices
        wig_rank=space_basis(:,1);
        lab_proj=space_basis(:,2);
        mol_proj=space_basis(:,3);
        swap_idx=wig_rank.*(4*wig_rank.^2+6*(wig_rank-mol_proj)+5)/3-mol_proj-lab_proj+1;
        body_ops={Lx(swap_idx,swap_idx),Ly(swap_idx,swap_idx),Lz(swap_idx,swap_idx)};

        % Get the diffusion tensor in the molecular frame
        tau_c=double(parameters.tau_c);
        if isscalar(tau_c)
            dten=eye(3)/(6*tau_c);
        else
            dten=inv(6*tau_c);
        end

        % Build the body-fixed rotational diffusion operator
        Rd=sparse(size(Lx,1),size(Lx,1));
        for j=1:3
            for k=1:3
                Rd=Rd+dten(j,k)*body_ops{j}*body_ops{k};
            end
        end

        % Get the potential coefficients, the rank zero term is a constant
        xlk=sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c);

        % Extract the zero lab projection block, which contains the equilibrium state for a director along the field
        zero_idx=find(lab_proj==0);

        % Assemble that block with the potential terms in the director frame
        rd_block=Rd(zero_idx,zero_idx)+xlk{1}*speye(numel(zero_idx));
        for n=2:numel(xlk)
            for k=1:(2*(2*(n-1))+1)
                rd_block=rd_block+xlk{n}(k)*D{2*(n-1)}{2*(n-1)+1,k}(zero_idx,zero_idx);
            end
        end
        rd_block=full(rd_block);
        if norm(rd_block-rd_block','fro')>1e-10*norm(rd_block,'fro')
            error('the potential-symmetrised diffusion operator is not Hermitian.');
        end

        % Get the equilibrium state as the lowest eigenvector of the block, with the |0,0,0> component made positive
        [rd_vecs,rd_vals]=eig((rd_block+rd_block')/2,'vector');
        [rd_vals,idx]=sort(rd_vals);
        rd_vecs=rd_vecs(:,idx);

        % Reject a truncated mode with no resolvable isotropic component
        if abs(rd_vecs(1,1))<=eps
            error('Spinach:gridfree:equilibrium','no isotropic overlap in the lowest mode, increase max_rank.');
        end
        psi_zero=rd_vecs(:,1)*conj(rd_vecs(1,1))/abs(rd_vecs(1,1));

        % Add the potential terms to the operator, rotating them from the director frame into the lab frame
        Rd=Rd+xlk{1}*speye(size(Lx,1));
        for n=2:numel(xlk)
            tilt_wig=wigner(2*(n-1),0,-parameters.director_tilt,0);
            for m=1:(2*(2*(n-1))+1)
                for k=1:(2*(2*(n-1))+1)
                    Rd=Rd+xlk{n}(k)*tilt_wig(2*(n-1)+1,m)*D{2*(n-1)}{m,k};
                end
            end
        end

        % Rotate the equilibrium state from the director frame into the lab frame
        P=sparse(size(Lx,1),1);
        for n=0:parameters.max_rank
            tilt_wig=wigner(n,0,-parameters.director_tilt,0);
            rank_sel=(wig_rank(zero_idx)==n);
            for m=1:(2*n+1)
                tgt_idx=n*(4*n^2+6*(n-(n+1-m))+5)/3-(n+1-m)-mol_proj(zero_idx(rank_sel))+1;
                P=P+sparse(tgt_idx,1,psi_zero(rank_sel)*tilt_wig(n+1,m),size(Lx,1),1);
            end
        end

        % Report the lowest eigenvalue, which should be zero in a complete basis
        report(spin_system,['lowest eigenvalue of the diffusion operator in potential: ' num2str(rd_vals(1)) ' 1/s']);
        report(spin_system,['next eigenvalue of the diffusion operator in potential:   ' num2str(rd_vals(2)) ' 1/s']);
        if rd_vals(1)>1e-6*rd_vals(2)
            report(spin_system,'WARNING - the equilibrium state is not converged, increase max_rank.');
        end

    elseif isscalar(parameters.tau_c)
        
        % Isotropic rotational diffusion
        diff_iso=1/(6*parameters.tau_c);
        Rd=diff_iso*(Lx*Lx+Ly*Ly+Lz*Lz);
        
    elseif (size(parameters.tau_c,1)==3)&&...
           (size(parameters.tau_c,2)==3)
        
        % Anisotropic rotational diffusion
        dten=inv(6*parameters.tau_c);
        Rd=dten(1,1)*Lx*Lx+dten(1,2)*Lx*Ly+dten(1,3)*Lx*Lz+...
           dten(2,1)*Ly*Lx+dten(2,2)*Ly*Ly+dten(2,3)*Ly*Lz+...
           dten(3,1)*Lz*Lx+dten(3,2)*Lz*Ly+dten(3,3)*Lz*Lz;
        
    else
        
        % Complain and bomb out
        error('invalid correlation time specification.');
        
    end
    
    % Add diffusion operator
    R=R-polyadic({{Rd,speye(spn_dim)}});
    
end

% Inflate polyadics if necessary
if ~ismember('polyadic',spin_system.sys.enable)
    H=clean_up(spin_system,inflate(H),spin_system.tols.liouv_zero);
    R=clean_up(spin_system,inflate(R),spin_system.tols.liouv_zero);
    K=clean_up(spin_system,inflate(K),spin_system.tols.liouv_zero);
end

% Inform the user
H_whos=whos('H'); report(spin_system,['memory footprint of H array: ' num2str(H_whos.bytes/1024^3) ' GB']);
R_whos=whos('R'); report(spin_system,['memory footprint of R array: ' num2str(R_whos.bytes/1024^3) ' GB']);
K_whos=whos('K'); report(spin_system,['memory footprint of K array: ' num2str(K_whos.bytes/1024^3) ' GB']);

% Project initial and detection states into D[0,0,0] unless there is a potential
if ~isfield(parameters,'potential')
    P=sparse(1,1,1,spc_dim,1);
end
if isfield(parameters,'rho0')
    parameters.rho0=kron(P,parameters.rho0);
end
if isfield(parameters,'coil')
    parameters.coil=kron(P,parameters.coil);
end

% Report to the user
report(spin_system,'running the pulse sequence...');

% Call the pulse sequence
answer=pulse_sequence(spin_system,parameters,H,R,K);
    
end

% Default parameters
function parameters=defaults(spin_system,parameters)
if ~isfield(parameters,'offset')
    report(spin_system,'parameters.offset field not set, assuming zero offsets.');
    parameters.offset=zeros(size(parameters.spins));
end
if ~isfield(parameters,'verbose')
    report(spin_system,'parameters.verbose field not set, silencing array operations.');
    parameters.verbose=0;
end
if ~isfield(parameters,'needs')
    parameters.needs={};
end
end

% Consistency enforcement
function grumble(spin_system,pulse_sequence,parameters,assumptions)
if isfield(parameters,'rframes')
    error('numerical rotating frame transformation is not supported by SLE formalism.');
end

% Spherical grid
if isfield(parameters,'grid')
    error('spherical integration is a part of the SLE formalism, this parameter is unnecessary.');
end

% Formalism 
if ~ismember(spin_system.bas.formalism,{'zeeman-liouv','sphten-liouv'})
    error('this function is only available in Liouville space.');
end 

% Rotor rank
if ~isfield(parameters,'max_rank')
    error('parameters.max_rank subfield must be present.');
elseif (~isnumeric(parameters.max_rank))||(~isreal(parameters.max_rank))||...
       (mod(parameters.max_rank,1)~=0)||(parameters.max_rank<0)
    error('parameters.max_rank must be a positive real integer.');
end

% Spinning rate
if isfield(parameters,'rate')&&((~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
                                (~isscalar(parameters.rate))||(~isfinite(parameters.rate)))
    error('parameters.rate must be a finite real number.');
end

% Spinning axis
if isfield(parameters,'axis')&&((~isnumeric(parameters.axis))||(~isreal(parameters.axis))||...
                                (~isrow(parameters.axis))||(numel(parameters.axis)~=3)||...
                                (~all(isfinite(parameters.axis)))||(norm(parameters.axis,2)==0))
    error('parameters.axis must be a row vector of three finite real numbers with a non-zero norm.');
elseif isfield(parameters,'rate')&&(abs(parameters.rate)>0)&&(~isfield(parameters,'axis'))
    error('a non-zero parameters.rate requires parameters.axis to be specified.');
end

% Check rotational correlation time
if isfield(parameters,'tau_c')
    if (~isreal(parameters.tau_c))||(~isnumeric(parameters.tau_c))
        error('parameters.tau_c must have real elements.');
    end
    if (~isscalar(parameters.tau_c)&&~isequal(size(parameters.tau_c),[3 3]))||...
       any(~isfinite(parameters.tau_c),'all')
        error('parameters.tau_c must be a finite scalar or a finite 3x3 matrix.');
    end
    if isscalar(parameters.tau_c)&&(parameters.tau_c<=0)
        error('parameters.tau_c must be positive.');
    end
    if numel(parameters.tau_c)==9
        tau_c_asym=norm(parameters.tau_c-parameters.tau_c','fro');
        if (tau_c_asym>1e-12*norm(parameters.tau_c,'fro'))||...
           any(eig((parameters.tau_c+parameters.tau_c')/2)<=0)
            error('3x3 parameters.tau_c must be symmetric positive definite.');
        end
    end
end

if isfield(parameters,'director_tilt')&&(~isfield(parameters,'potential'))
    error('parameters.director_tilt only makes sense together with parameters.potential.');
end
if isfield(parameters,'potential')
    if ~isfield(parameters,'tau_c')
        error('parameters.tau_c must be specified when parameters.potential is present.');
    end
    if isfield(parameters,'rate')&&(abs(parameters.rate)>0)
        error('parameters.potential cannot be combined with sample spinning.');
    end
    if ~isfield(parameters,'director_tilt')
        error('parameters.director_tilt must be specified when parameters.potential is present.');
    end
    if (~isnumeric(parameters.director_tilt))||(~isreal(parameters.director_tilt))||...
       (~isscalar(parameters.director_tilt))||(~isfinite(parameters.director_tilt))||...
       (parameters.director_tilt<0)||(parameters.director_tilt>pi)
        error('parameters.director_tilt must be a real number between 0 and pi (radians).');
    end
    if iscell(parameters.potential)
        pot_terms=parameters.potential(:);
    else
        pot_terms=num2cell(parameters.potential(:));
    end
    if isempty(pot_terms)||(~all(cellfun(@isstruct,pot_terms)))
        error('parameters.potential must be a structure array or a cell array of structures.');
    end
    pot_pairs=zeros(numel(pot_terms),2);
    for n=1:numel(pot_terms)
        if (~isscalar(pot_terms{n}))||(~isequal(sort(fieldnames(pot_terms{n})),{'K';'L';'c'}))
            error('each term of parameters.potential must be a scalar structure with fields L, K, and c.');
        end
        pot_term=pot_terms{n};
        if (~isnumeric(pot_term.L))||(~isreal(pot_term.L))||(~isscalar(pot_term.L))||...
           (mod(pot_term.L,2)~=0)||(pot_term.L<2)
            error('potential rank L must be an even integer not smaller than 2.');
        end
        if (~isnumeric(pot_term.K))||(~isreal(pot_term.K))||(~isscalar(pot_term.K))||...
           (mod(pot_term.K,2)~=0)||(pot_term.K<0)||(pot_term.K>pot_term.L)
            error('potential projection K must be an even integer with 0<=K<=L.');
        end
        if (~isnumeric(pot_term.c))||(~isreal(pot_term.c))||(~isscalar(pot_term.c))||...
           (~isfinite(pot_term.c))
            error('potential coefficient c must be a finite real number.');
        end
        pot_pairs(n,:)=[double(pot_term.L) double(pot_term.K)];
    end
    if size(unique(pot_pairs,'rows'),1)~=size(pot_pairs,1)
        error('each combination of L and K can only appear once in parameters.potential.');
    end
end

if isfield(parameters,'add_terms')
    if ~iscell(parameters.add_terms)
        error('parameters.add_terms must be a cell array of two-element cell arrays.');
    end
    spn_dim=spin_system.bas.offsets(end);
    for n=1:numel(parameters.add_terms)
        if (~iscell(parameters.add_terms{n}))||...
           (numel(parameters.add_terms{n})~=2)
            error('each element of parameters.add_terms must be a two-element cell array.');
        end
        if (~isnumeric(parameters.add_terms{n}{1}))||...
           (~isscalar(parameters.add_terms{n}{1}))||...
           (~isfinite(parameters.add_terms{n}{1}))
            error('the first element of each parameters.add_terms cell must be a finite numeric scalar.');
        end
        if (~isnumeric(parameters.add_terms{n}{2}))||...
           (size(parameters.add_terms{n}{2},1)~=spn_dim)||...
           (size(parameters.add_terms{n}{2},2)~=spn_dim)
            error(['the second element of each parameters.add_terms cell must be '...
                   'a numeric matrix with the dimension of the spin state space.']);
        end
    end
end

% Pulse sequence
if ~isa(pulse_sequence,'function_handle')
    error('pulse_sequence argument must be a function handle.');
end

% Assumptions
if ~ischar(assumptions)
    error('assumptions argument must be a character string.');
end

% Active spins
if ~isfield(parameters,'spins')
    error('working spins must be specified in parameters.spins field.');
elseif isempty(parameters.spins)
    error('parameters.spins variable cannot be empty.');
elseif ~iscell(parameters.spins)
    error('parameters.spins variable must be a cell array.');
elseif ~all(cellfun(@ischar,parameters.spins))
    error('all elements of parameters.spins cell array must be strings.');
elseif any(~ismember(parameters.spins,spin_system.comp.isotopes))
    error('parameters.spins refers to a spin that is not present in the system.');
end

% Offsets
if isempty(parameters.offset)
    error('parameters.offset variable cannot be empty.');
elseif ~isnumeric(parameters.offset)
    error('parameters.offset variable must be an array of real numbers.');
elseif ~isfield(parameters,'spins')
    error('parameters.spins variable must be specified alongside parameters.offset variable.');
elseif numel(parameters.offset)~=numel(parameters.spins)
    error('parameters.offset variable must have the same number of elements as parameters.spins.');
end

if (~iscell(parameters.needs))||any(~cellfun(@ischar,parameters.needs(:)))
    error('parameters.needs must be a cell array of character strings.');
end
if any(~ismember(parameters.needs(:),{'iso_eq'}))
    error('parameters.needs may only contain ''iso_eq'' in this context.');
end

end

% No god and no religion can survive ridicule. No political church, 
% no nobility, no royalty or other fraud, can face ridicule in a fair
% field, and live.
%
% Mark Twain

