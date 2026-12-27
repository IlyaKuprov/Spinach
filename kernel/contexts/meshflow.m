% First draft of the magnetohydrodynamics context for microfluidic simu-
% lations. Generates evolution generators and passes them on to the pul-
% se sequence function, which should be supplied as a handle. Syntax:
%
%         answer=meshflow(spin_system,pulse_sequence,parameters)
%
% Parameters:
%
%  pulse_sequence     - pulse sequence function handle. See the
%                       experiments directory for the list of
%                       pulse sequences that ship with Spinach.
%
% Supply paired cell arrays of spatial maps and spin operators or
% states. Each map has one entry per active Voronoi cell in the order
% of mesh.idx.active, where mesh=spin_system.mesh. For vertex data v,
% use v(mesh.idx.active).
%
%    parameters.H_ph    - Hamiltonian maps
%    parameters.H_op    - corresponding Hamiltonians
%
%    parameters.R_ph    - relaxation maps
%    parameters.R_op    - corresponding relaxation superoperators
%
%    parameters.K_ph    - kinetics maps
%    parameters.K_op    - corresponding kinetics superoperators
%
%    parameters.rho0_ph - initial state distributions
%    parameters.rho0_st - corresponding spin states from state()
%
%    parameters.coil_ph - detection sensitivity maps
%    parameters.coil_st - corresponding detection states from state()
%
% Each pair must have equal counts. Spin operators are square in the
% selected basis; paired empty operator lists give a zero generator.
% Each state list must contain at least one full spin column.
%
% Operator maps form diagonal spatial factors. Initial and detection
% maps form spatial columns paired with the spin state columns, e.g.
%
%           parameters.rho0_ph={Ph1,Ph2};
%           parameters.rho0_st={rho1,rho2};
%
%  parameters.*       - additional subfields may be required by your
%                       pulse sequence - check its documentation page
%
% Outputs:
%
%   This function returns whatever the pulse sequence returns.
%
% a.acharya@soton.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=meshflow.m>

function answer=meshflow(spin_system,pulse_sequence,parameters)

% Check consistency
grumble(spin_system,pulse_sequence,parameters);

% Get diffusion and flow generator
F=flow_gen(spin_system,parameters);

% Get problem dimensions
spc_dim=spin_system.mesh.vor.ncells;  
spn_dim=spin_system.bas.offsets(end); problem_dim=spc_dim*spn_dim;
report(spin_system,['lab space problem dimension     ' num2str(spc_dim)]);
report(spin_system,['spin space problem dimension    ' num2str(spn_dim)]);
report(spin_system,['Fokker-Planck problem dimension ' num2str(problem_dim)]);
parameters.spc_dim=spc_dim; parameters.spn_dim=spn_dim;

% Build Hamiltonian superoperator out of phantoms
polyadic_cores={{sparse([],[],[],spc_dim,spc_dim),...
                 sparse([],[],[],spn_dim,spn_dim)}};
for n=1:numel(parameters.H_ph)
    polyadic_cores{n}=cell(1,2);
    polyadic_cores{n}{1}=spdiags(parameters.H_ph{n}(:),0,spc_dim,spc_dim);
    polyadic_cores{n}{2}=parameters.H_op{n};
end
H=polyadic(polyadic_cores);

% Build relaxation superoperator out of phantoms
polyadic_cores={{sparse([],[],[],spc_dim,spc_dim),...
                 sparse([],[],[],spn_dim,spn_dim)}};
for n=1:numel(parameters.R_ph)
    polyadic_cores{n}=cell(1,2);
    polyadic_cores{n}{1}=spdiags(parameters.R_ph{n}(:),0,spc_dim,spc_dim);
    polyadic_cores{n}{2}=parameters.R_op{n};
end
R=polyadic(polyadic_cores);

% Build kinetics superoperator out of phantoms
polyadic_cores={{sparse([],[],[],spc_dim,spc_dim),...
                 sparse([],[],[],spn_dim,spn_dim)}};
for n=1:numel(parameters.K_ph)
    polyadic_cores{n}=cell(1,2);
    polyadic_cores{n}{1}=spdiags(parameters.K_ph{n}(:),0,spc_dim,spc_dim);
    polyadic_cores{n}{2}=parameters.K_op{n};
end
K=polyadic(polyadic_cores);

% Spin-independent spatial motion
F=polyadic({{F,opium(spn_dim,1)}});

% Dummy gradients for now
G=polyadic({{0}});

% Inflate polyadic objects if necessary
if ~ismember('polyadic',spin_system.sys.enable)

    % Expand all five operators before propagation
    H=inflate(H); R=inflate(R); K=inflate(K);
    G=inflate(G); F=inflate(F);

end

% Build the initial condition out of phantoms
parameters.rho0=0;
for n=1:numel(parameters.rho0_ph)
    parameters.rho0=parameters.rho0+kron(parameters.rho0_ph{n}(:),...
                                         parameters.rho0_st{n});
end

% Build the detection state out of phantoms
parameters.coil=0;
for n=1:numel(parameters.coil_ph)
    parameters.coil=parameters.coil+kron(parameters.coil_ph{n}(:),...
                                         parameters.coil_st{n});
end

% Call the pulse sequence
answer=pulse_sequence(spin_system,parameters,H,R,K,G,F);

end

% Consistency enforcement
function grumble(spin_system,pulse_sequence,parameters)
if ~isfield(spin_system,'mesh')
    error('mesh information is missing from the spin_system structure.');
end
if ~isfield(spin_system.mesh,'idx')
    error('indexing information is missing from spin_system.mesh structure.');
end
if ~isfield(spin_system.mesh,'vor')
    error('Voronoi tessellation information is missing from spin_system.mesh structure.');
end
if ~isa(pulse_sequence,'function_handle')
    error('pulse_sequence argument must be a function handle.');
end
spc_dim=spin_system.mesh.vor.ncells;
spn_dim=spin_system.bas.offsets(end);
maps={'H_ph','R_ph','K_ph','rho0_ph','coil_ph'};
factors={'H_op','R_op','K_op','rho0_st','coil_st'};
for n=1:numel(maps)
    if ~isfield(parameters,maps{n})||~isfield(parameters,factors{n})
        error('parameters.%s and parameters.%s are required.',maps{n},factors{n});
    end
    ph=parameters.(maps{n});
    spin=parameters.(factors{n});
    if ~iscell(ph)||~iscell(spin)||(numel(ph)~=numel(spin))
        error('%s and %s must be cell arrays with equal counts.',maps{n},factors{n});
    end
    if endsWith(factors{n},'_st')
        if isempty(spin)
            error('%s must contain at least one spin state.',factors{n});
        end
        shape=[spn_dim 1];
    else
        shape=[spn_dim spn_dim];
    end
    for k=1:numel(ph)
        if numel(ph{k})~=spc_dim
            error('%s{%d} must have one entry per active mesh cell.',maps{n},k);
        end
        if ~isequal(size(spin{k}),shape)
            error('%s{%d} must be %d by %d.',factors{n},k,shape(1),shape(2));
        end
    end
end
end

% Штык-нож на СВД имеет важное педагогическое значение. Если солдат или
% курсант на стрельбище ни разу не попал в мишень (или просто не выполнил
% норматив), он должен был примкнуть штык, ползком по-пластунски добрать-
% ся до мишени, заколоть ее штыком прямо в десятку и ползком же вернуться
% назад. После пары итераций меткость резко возрастала.
%
% Russian Internet folklore

