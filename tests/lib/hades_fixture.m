% Constructs a one-spin Hilbert control problem without compiling it. Syntax:
%
%    [spin_system,control,pool_guard]=hades_fixture()
%
% Outputs:
%
%    spin_system - minimal quiet Spinach system for optimcon
%
%    control     - one second of Sy control for unit Sz to Sx transfer
%
%    pool_guard  - request this output for parallel coverage: it owns
%                  a two-worker Spinach pool if none exists, otherwise
%                  it is empty and the caller's pool remains untouched

function [spin_system,control,pool_guard]=hades_fixture()

% Borrow any existing pool; only explicit parallel tests need to acquire one
pool_guard=[];
if (nargout==3)&&isempty(gcp('nocreate'))

    % Use public Spinach setup for the temporary pool
    sys.magnet=1;
    sys.isotopes={'1H'};
    sys.output='hush';
    sys.disable={'hygiene'};
    sys.parallel={'processes',2};
    inter.zeeman.scalar={0};
    create(sys,inter);
    pool=gcp('nocreate');
    pool_guard=onCleanup(@()delete(pool));
    assert(pool.NumWorkers==2,'two workers are required for the parallel regression.');

end

% Set the Hilbert-space numerical policy
spin_system.sys.output='hush';
spin_system.sys.enable={};
spin_system.sys.disable={};
spin_system.tols.liouv_zero=1e-14;
spin_system.tols.small_matrix=64;
spin_system.tols.dense_matrix=0.5;
spin_system.tols.prop_chop=1e-14;
spin_system.bas.formalism='zeeman-hilb';
spin_system.comp.isotopes={'E'};

% Rotate normalised longitudinal magnetisation into the transverse plane
S=pauli(2);
control.isotopes={'E'};
control.channels=1;
control.operators={S.y};
control.rho_init={S.z/norm(S.z,'fro')};
control.rho_targ={S.x/norm(S.x,'fro')};
control.pwr_levels=1;
control.pulse_dt=1;
control.drifts={{sparse(2,2)}};

% Specify an unconstrained eight-iteration search
control.method='hades';
control.hades_length=3;
control.hades_sigma=0.02;
control.hades_step=0.25;
control.max_iter=8;
control.penalties={'none'};
control.p_weights=0;
control.plotting={};

end


