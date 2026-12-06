% Designs a four-slice proton excitation pulse that transfers longitudinal
% magnetisation to positive x despite RF and resonance-offset variation.
% HADES (Lindale, Sarkar, and Reif, arXiv:2612.01801v1) trains on all
% three offsets at one randomly selected RF strength per batch. The
% four corners of the offset/RF grid form a fixed convergence monitor;
% the reported final transfer uses all nine members. This is a small
% demonstration of the method, not a reproduction of the alanine study.
% The stopping test uses gains in the best fixed-set score, whereas the
% trace and final pulse show the current accepted solution.
%
% Calculation time: 4 min 3 s on one process worker, including pool startup.
%
% talos@spindynamics.org

function features_hades()

% Single proton in a high-field rotating frame
sys.magnet=14.1;
sys.isotopes={'1H'};
sys.parallel={'processes',1};
inter.zeeman.scalar={0};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);
spin_system=assume(spin_system,'nmr');

% Normalised longitudinal source and transverse target
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
Lz=operator(spin_system,'Lz','1H');
control.rho_init={Lz/norm(Lz,'fro')};
control.rho_targ={Lx/norm(Lx,'fro')};

% Four Cartesian RF slices at three power settings and three offsets
control.isotopes={'1H'};
control.channels=[1 1];
control.drifts={{hamiltonian(spin_system)}};
control.operators={Lx,Ly};
control.off_ops={Lz};
control.offsets={[-250 0 250]};
nominal_hz=1000;
control.pwr_levels=2*pi*nominal_hz*[0.9 1 1.1];
control.pulse_dt=125e-6*ones(1,4);
control.penalties={'none'};
control.p_weights=0;
control.plotting={};

% Give the centre of each distribution twice the mass of either edge
mass=[1;2;1];
control.ens_weights=@(c)mass(c(:,3)).*mass(c(:,4));
control.hades_groups=@(c)c(:,3);
control.hades_check=@(c)(c(:,3)~=2)&(c(:,4)~=2);

% Hold each RF batch for two iterations and retain the native stopping criterion
control.method='hades';
control.hades_length=2;
control.hades_sigma=0.04;
control.hades_step=0.02;
control.max_iter=1200;
spin_system=optimcon(spin_system,control);

% Start from a weak positive y pulse and a repeatable batch/probe sequence
guess=[zeros(1,4);0.25*ones(1,4)];
rng(7,'twister');
check_weights=spin_system.control.ens_weights.*spin_system.control.hades_check;
monitor=[];
[pulse,data]=fmaxnewton(spin_system,@record_check,guess);

% Report the returned pulse, not the best historical monitor score
[~,full_score]=grape_xy(pulse,spin_system);
fprintf('%d iterations, %d checks: corner monitor %.12f, full weighted transfer %.12f\n',...
        data.count.iter,numel(monitor),monitor(end),full_score(1));

% Plot the measured fixed-set trace and the corresponding nominal RF pulse
kfigure();
subplot(2,1,1);
plot((0:(numel(monitor)-1))*control.hades_length,monitor);
kxlabel('HADES iteration');
kylabel('Corner transfer');
kgrid();
subplot(2,1,2);
edges=[0 cumsum(control.pulse_dt)];
stairs(1e6*edges,nominal_hz*pulse(:,[1:end end]).');
kxlabel('Time (microseconds)');
kylabel('Nominal RF (Hz)');
klegend({'x','y'});
kgrid();

    % Record existing monitor evaluations without propagating any extra cases
    function [traj,fidelity]=record_check(w,system)

        % Forward-only GRAPE on the support chosen by the optimiser
        [traj,fidelity]=grape_xy(w,system);
        if isequal(system.control.ens_weights,check_weights)

            % Only the four-corner support contributes to the plotted trace
            monitor(end+1)=fidelity(1);

        end

    end

end


