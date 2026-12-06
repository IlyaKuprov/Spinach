% Constructs a one-spin Hilbert control problem without compiling it. Syntax:
%
%    [spin_system,control]=hades_fixture()
%
% Outputs:
%
%    spin_system - minimal quiet Spinach system for optimcon
%
%    control     - one second of Sy control for unit Sz to Sx transfer

function [spin_system,control]=hades_fixture()

% Exercise multi-worker reductions regardless of the preceding test's pool
pool=gcp('nocreate');
if (~isempty(pool))&&(pool.NumWorkers==1)
    delete(pool);
end
if isempty(gcp('nocreate'))
    parpool('Processes',2);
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
control.l_bound=-100;
control.u_bound=100;
control.plotting={};

end


