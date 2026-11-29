% State-dependent secular distant dipolar Hamiltonian on an imaging grid.
% Syntax:
%
%       [feedback,ops]=ddf_hamiltonian(spin_system,parameters)
%
% Parameters:
%
%    groups        - row cell array of spin index rows partitioning the sites
%    frames        - one integer per group; equal labels share a rotating frame
%    magnetisation - signed equilibrium magnetisation in A/m for each group;
%                    zero selects a passive target
%    rho_ref       - local spin-state column defining these magnetisations
%                    by the longitudinal projection of each active group
%    field         - linear map from voxel magnetisations (N-by-3, A/m)
%                    to the secular field in the same voxel order (N-by-3, T)
%    npts          - Cartesian grid counts; N is their product
%
% Outputs:
%
%    feedback      - function of a spin-fast state column returning the
%                    dipolar commutation superoperator in rad/s
%    ops           - group-by-axis cell array of local spin commutators
%
% All groups see the longitudinal field; a transverse field acts only
% within its source frame. Detection weights do not enter this calculation.
%
% talos@spindynamics.org

function [feedback,ops]=ddf_hamiltonian(spin_system,parameters)

% Check consistency
grumble(spin_system,parameters);

% Build the local spin commutators and magnetisation probes once per group
labels={'Lx','Ly','Lz'};
ngroups=numel(parameters.groups);
ops=cell(ngroups,3);
probes=cell(ngroups,1);
scale=zeros(1,ngroups);
gamma=zeros(1,ngroups);
probe_norm=zeros(1,ngroups);
spn_dim=spin_system.bas.offsets(end);
longitudinal=sparse(spn_dim,spn_dim);
for q=1:ngroups

    % All spins in one rotating frame have the same gyromagnetic ratio
    sites=parameters.groups{q};
    gamma(q)=spin(spin_system.comp.isotopes{sites(1)});
    cols=cell(1,3);
    for a=1:3

        ops{q,a}=operator(spin_system,labels{a},sites);
        cols{a}=coil_state(spin_system,labels{a},sites);

    end
    probes{q}=[cols{:}];
    probe_norm(q)=norm(probes{q},'fro');
    longitudinal=longitudinal-gamma(q)*ops{q,3};

    % Calibrate the moment density independently of the receiver
    if parameters.magnetisation(q)~=0

        ref=cols{3}'*parameters.rho_ref;
        if (~isfinite(ref))||(real(ref)==0)||...
           (abs(imag(ref))>spin_system.tols.liouv_zero*abs(real(ref)))
            error('each active source needs a real nonzero longitudinal reference.');

        end
        scale(q)=parameters.magnetisation(q)/real(ref);

    end

end

% Retain the local probes and geometry for the nonlinear integrator
frames=parameters.frames;
field=parameters.field;
nvox=prod(parameters.npts);
feedback=@hamiltonian_at;

    % Assemble the dipolar commutator from the current stage state
    function H=hamiltonian_at(rho)

        % Split spin-fast storage into local spin states
        states=reshape(rho,spn_dim,nvox);
        state_norm=vecnorm(states).';
        H=sparse(numel(rho),numel(rho));
        for frame=unique(frames(scale~=0))

            % Sum the sources that precess together before applying the field map
            magn=zeros(nvox,3);
            for b=find((frames==frame)&(scale~=0))

                moments=transpose(probes{b}'*states);
                bound=probe_norm(b)*state_norm;
                if any(abs(imag(moments))>spin_system.tols.liouv_zero*bound,'all')

                    error('non-real Cartesian magnetisation in a source group.');

                end
                magn=magn+scale(b)*real(moments);

            end
            local=field(magn);
            if (~isfloat(local))||(~isreal(local))||(~isequal(size(local),[nvox 3]))||...
               any(~isfinite(local),'all')
                error('field must return three real finite components per voxel.');

            end

            % The longitudinal component shifts every target in every frame
            H=H+kron(spdiags(local(:,3),0,nvox,nvox),longitudinal);

            % Only co-rotating targets experience the transverse components
            for t=find(frames==frame)

                for c=1:2

                    H=H+kron(spdiags(-gamma(t)*local(:,c),0,nvox,nvox),ops{t,c});

                end

            end

        end

    end

end

% Consistency enforcement
function grumble(spin_system,parameters)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('a Liouville-space basis is required.');
end
if ~iscell(parameters.groups)||~isrow(parameters.groups)||isempty(parameters.groups)
    error('groups must be a non-empty row of spin index lists.');
end
for q=1:numel(parameters.groups)
    sites=parameters.groups{q};
    if ~isnumeric(sites)||~isreal(sites)||~isrow(sites)||isempty(sites)
        error('each group must contain a row of spin indices.');
    end
end
if ~isequal(sort([parameters.groups{:}]),1:spin_system.comp.nspins)
    error('groups must partition the spin sites.');
end
if ~isnumeric(parameters.frames)||~isreal(parameters.frames)||...
   ~isequal(size(parameters.frames),size(parameters.groups))||...
   any(~isfinite(parameters.frames))||any(mod(parameters.frames,1))
    error('frames must supply one finite integer per group.');
end
for frame=unique(parameters.frames)
    sites=[parameters.groups{parameters.frames==frame}];
    if numel(unique(spin_system.comp.isotopes(sites)))~=1
        error('a common frame must contain a single isotope.');
    end
end
if ~isfloat(parameters.magnetisation)||~isreal(parameters.magnetisation)||...
   ~isequal(size(parameters.magnetisation),size(parameters.groups))||...
   any(~isfinite(parameters.magnetisation))
    error('magnetisation must supply one real finite value per group in A/m.');
end
if ~isfloat(parameters.rho_ref)||~isequal(size(parameters.rho_ref),[spin_system.bas.offsets(end) 1])||...
   any(~isfinite(parameters.rho_ref))
    error('rho_ref must be a finite local spin-state column.');
end
if ~isa(parameters.field,'function_handle')
    error('field must be a function handle.');
end
if ~isnumeric(parameters.npts)||~isreal(parameters.npts)||~isrow(parameters.npts)||...
   isempty(parameters.npts)||(numel(parameters.npts)>3)||any(parameters.npts<1)||...
   any(~isfinite(parameters.npts))||any(mod(parameters.npts,1))
    error('npts must give one to three positive integer voxel counts.');
end
end


