% Probe-scale comparison inspired by Fig. 2 of Lindale,
% Sarkar, and Reif, arXiv:2612.01801v1. Instead of its model
% objective, use the real Lz-to-Lx overlap from two resonant
% hard pulses on a proton ensemble with two RF scale factors.
% Optimise the nominal flip angles of the x and y pulses with
% LBFGS and HADES from the same point near a subsidiary peak.
% The large probe cancels the fast harmonic in the symmetric
% first difference; the optimiser still accepts steps on the
% unsmoothed overlap. The plot shows endpoints, not paths.
%
% Calculation time: 36-45 s on one worker, including pool startup in the 45 s run.
%
% talos@spindynamics.org

function hades_landscape()

% Resonant proton and exact one-spin Liouville basis
sys.magnet=14.1;
sys.isotopes={'1H'};
sys.parallel={'processes',1};
sys.scratch=tempdir;
inter.zeeman.scalar={0.0};
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Rotating-frame drift, RF controls, and normalised states
H=hamiltonian(assume(spin_system,'nmr'));
Lx=operator(spin_system,'Lx','1H');
Ly=operator(spin_system,'Ly','1H');
rho_init=state(spin_system,'Lz','1H');
rho_targ=state(spin_system,'Lx','1H');
rho_init=rho_init/norm(rho_init,2);
rho_targ=rho_targ/norm(rho_targ,2);

% Two rectangular slices with only x then y enabled
rf_scale=[1 5];
mass=[0.8 0.2];
control.isotopes={'1H'};
control.channels=[1; 1];
control.drifts={{H}};
control.operators={Lx,Ly};
control.rho_init={rho_init};
control.rho_targ={rho_targ};
control.pulse_dt=[250e-6 250e-6];
control.pwr_levels=2*pi*1e3*rf_scale;
control.ens_weights=@(c)mass(c(:,3)).';
control.freeze=logical([0 1; 1 0]);
control.penalties={'none'};
control.p_weights=0;
control.plotting={};
control.max_iter=40;
control.method='lbfgs';

% Convert nominal flip angles in radians to normalised amplitudes
angle_scale=control.pwr_levels(1)*control.pulse_dt(1);
guess=diag([0.08 0.55])/angle_scale;

% Establish a common starting overlap and projected gradient
oc_system=optimcon(spin_system,control);
[~,start_fid,gradient]=grape_xy(guess,oc_system);
grad_norm=norm(gradient(~control.freeze),2);
fprintf('Initial overlap: %.12f; free gradient norm: %.12f\n',...
        start_fid(1),grad_norm);

% Compare the returned endpoints and evaluation counts
labels={'LBFGS','HADES (small probe)','HADES (large probe)'};
sigma=[0.02 pi/rf_scale(2)];
angles=zeros(2,3);
scores=zeros(1,3);
for n=1:3

    % The first run is LBFGS, the other two are HADES
    if n>1

        % Change only the probe scale between the two HADES runs
        control.method='hades';
        control.hades_length=10;
        control.hades_sigma=sigma(n-1)/angle_scale;
        control.hades_step=1/angle_scale;
        oc_system=optimcon(spin_system,control);

    end

    % Start each optimiser from the same waveform and RNG state
    rng(0,'twister');
    timer=tic;
    [pulse,data]=fmaxnewton(oc_system,@grape_xy,guess);
    elapsed=toc(timer);

    % Re-evaluate on the common full ensemble at the returned waveform
    [~,fidelity]=grape_xy(pulse,oc_system);
    scores(n)=fidelity(1);
    angles(:,n)=angle_scale*diag(pulse);
    fprintf('%s: overlap %.12f, angles (%+.9f, %+.9f) deg, ',...
            labels{n},scores(n),rad2deg(angles(:,n)));
    fprintf('%d iterations, %d evaluations (%d with gradient), %.3f s\n',...
            data.count.iter,data.count.fx,data.count.gfx,elapsed);

end

% Use the exact resonant rotation formula to draw the dense contour
overlap=@(a,b)mass(1)*cos(a).*sin(b)+...
              mass(2)*cos(rf_scale(2)*a).*sin(rf_scale(2)*b);
start_ang=angle_scale*diag(guess);
points=[start_ang angles];
mismatch=max(abs(overlap(points(1,:),points(2,:))-[start_fid(1) scores]));
fprintf('Maximum contour-to-GRAPE discrepancy at marked points: %.3g\n',mismatch);
[a,b]=meshgrid(linspace(-pi/4,pi/4,181),linspace(0,pi,361));

% Show the local and higher peaks with the actual solver endpoints
kfigure();
contourf(rad2deg(a),rad2deg(b),overlap(a,b),-1:0.05:1,'LineStyle','none');
hold on;
markers={'wo','ks','w+','kd'};
dots=gobjects(1,4);
for n=1:4

    % Distinct marker shapes keep nearby endpoints identifiable
    dots(n)=plot(rad2deg(points(1,n)),rad2deg(points(2,n)),markers{n},...
                 'MarkerSize',10,'LineWidth',1.5);

end
kxlabel('Nominal x-pulse flip angle (degrees)');
kylabel('Nominal y-pulse flip angle (degrees)');
ktitle('Weighted proton excitation overlap');
kcolourbar('Weighted proton excitation overlap');
clim([-1 1]);
klegend(dots,[{'Common start'} labels],'Location','southwest');

end

