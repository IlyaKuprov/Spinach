% State-dependent secular distant dipolar Hamiltonian on an imaging grid.
% Syntax:
%
%       H=ddf_hamiltonian(spin_system,parameters,H0)
%
% Parameters:
%
%    H0           - static numeric spin-space Hamiltonian from imaging()
%    frames       - one integer per spin site; equal labels share a rotating frame
%    rho_ref      - local spin-state column defining these magnetisations
%                    by the longitudinal projection of each active site
%    field        - 'grating' (direction and demag_factor), 'periodic'
%                    (demag_factor), 'isolated', or a prescribed linear
%                    map from voxel magnetisations (N-by-3, A/m) to tesla
%    npts         - Cartesian grid counts; N is their product
%
% Outputs:
%
%    H            - total H(time,state) in rad/s, ready for step().
%                   Source densities come from inter.magnetisation.
%
% All sites see the longitudinal field; a transverse field acts only
% within its source frame. Detection weights do not enter this calculation.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=ddf_hamiltonian.m>

function H=ddf_hamiltonian(spin_system,parameters,H0)

% Check consistency
grumble(spin_system,parameters,H0);

% Build the local spin commutators and magnetisation probes once per site
labels={'Lx','Ly','Lz'};
nsites=spin_system.comp.nspins;
ops=cell(nsites,3);
probes=cell(nsites,1);
scale=zeros(1,nsites);
gamma=spin_system.inter.gammas;
probe_size=zeros(1,nsites);
spn_dim=spin_system.bas.offsets(end);
longitudinal=sparse(spn_dim,spn_dim);
for q=1:nsites

    % All spins in one rotating frame have the same gyromagnetic ratio
    cols=cell(1,3);
    for a=1:3
        ops{q,a}=operator(spin_system,labels{a},q);
        cols{a}=coil_state(spin_system,labels{a},q);
    end
    probes{q}=[cols{:}];
    probe_size(q)=norm(probes{q},'fro');
    longitudinal=longitudinal-gamma(q)*ops{q,3};

    % Calibrate the moment density independently of the receiver
    if spin_system.inter.magnetisation(q)~=0

        % Scale the longitudinal reference to the site density
        ref=cols{3}'*parameters.rho_ref;
        if (~isfinite(ref))||(real(ref)==0)||...
           (abs(imag(ref))>spin_system.tols.liouv_zero*abs(real(ref)))
            error('each active source needs a real nonzero longitudinal reference.');
        end
        scale(q)=spin_system.inter.magnetisation(q)/real(ref);

    end

end

% Retain the local probes and geometry for the nonlinear integrator
frames=parameters.frames;
if isa(parameters.field,'function_handle')

    % Custom linear response in tesla per voxel magnetisation in A/m
    field=parameters.field;

else

    % Prepare the spatial kernel once for this acquisition grid
    switch parameters.field

        case 'grating'

            % Use the grating direction and uniform mode separately
            direction=parameters.direction;
            demag_factor=parameters.demag_factor;
            field=@(m)ddf_field(m,direction,demag_factor);

        otherwise

            % Build the periodic or isolated Cartesian convolution
            npts=parameters.npts;
            spacing=parameters.dims./npts;
            if strcmp(parameters.field,'periodic')
                symbol=ddf_periodic(npts,spacing,parameters.demag_factor);
            else
                symbol=ddf_bounded(npts,spacing);
            end
            field=@(m)ddf_cartesian(m,npts,symbol);

    end

end
nvox=prod(parameters.npts);
H=@hamiltonian_at;

    % Assemble the dipolar commutator from the current stage state
    function L=hamiltonian_at(~,rho)

        % Split spin-fast storage into local spin states
        states=reshape(rho,spn_dim,nvox);
        state_size=vecnorm(states,2).';
        L=H0;
        for frame=unique(frames(scale~=0))

            % Sum the sources that precess together before applying the field map
            magn=zeros(nvox,3);
            for b=find((frames==frame)&(scale~=0))

                % Project onto Cartesian probes and reject complex moments
                moments=transpose(probes{b}'*states);
                bound=probe_size(b)*state_size;
                if any(abs(imag(moments))>spin_system.tols.liouv_zero*bound,'all')
                    error('non-real Cartesian magnetisation in a source site.');
                end
                magn=magn+scale(b)*real(moments);

            end
            local=field(magn);
            if (~isfloat(local))||(~isreal(local))||(~isequal(size(local),[nvox 3]))||...
               any(~isfinite(local),'all')
                error('field must return three real finite components per voxel.');
            end

            % The longitudinal component shifts every target in every frame
            L=L+kron(spdiags(local(:,3),0,nvox,nvox),longitudinal);

            % Only co-rotating targets experience the transverse components
            for t=find(frames==frame)
                for c=1:2
                    L=L+kron(spdiags(-gamma(t)*local(:,c),0,nvox,nvox),ops{t,c});
                end
            end

        end

    end

end

% Consistency enforcement
function grumble(spin_system,parameters,H0)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('a Liouville-space basis is required.');
end
if ~isfield(spin_system.inter,'magnetisation')
    error('specify the material source densities in inter.magnetisation before create().');
end
if ~isnumeric(parameters.frames)||~isreal(parameters.frames)||...
   ~isequal(size(parameters.frames),[1 spin_system.comp.nspins])||...
   any(~isfinite(parameters.frames))||any(mod(parameters.frames,1))
    error('frames must supply one finite integer per site.');
end
for frame=unique(parameters.frames)
    if numel(unique(spin_system.comp.isotopes(parameters.frames==frame)))~=1
        error('a common frame must contain a single isotope.');
    end
end
if ~isfloat(parameters.rho_ref)||~isequal(size(parameters.rho_ref),[spin_system.bas.offsets(end) 1])||...
   any(~isfinite(parameters.rho_ref))
    error('rho_ref must be a finite local spin-state column.');
end
if ~isa(parameters.field,'function_handle')&&...
   (~ischar(parameters.field)||~isrow(parameters.field)||~ismember(parameters.field,{'grating','periodic','isolated'}))
    error('field must specify grating, periodic, isolated, or a linear field map.');
end
dim=spin_system.bas.offsets(end)*prod(parameters.npts);
if ~isa(H0,'double')||~isequal(size(H0),[dim dim])
    error('the static imaging Hamiltonian must be a numeric double matrix on this spin-space grid.');
end
end

