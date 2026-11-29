% Finite-gradient CRAZED echo build-up in CuSO4-doped water, Fig. 2 of
% Barros et al., https://doi.org/10.1063/1.3116107. The Fig. 1b sequence
% is repeated for each echo time and each of four excitation phases.
% The receiver is calibrated by a separate 90-degree, gradient-free
% acquisition; there is no fit to the digitised experimental points.
%
% Example: [residuals,peaks]=ddf_barros_water(2,16,0.002,8);
% periods is the number of modulation wavelengths in the reduced 1D
% grating (zero instead selects the full 8 mm 3D sphere). Use a positive
% integer points_per_wave, a positive max_step in seconds, and a positive
% integer workers count. The measured magnetisation is in units of M0.
% The full sphere at resolved pitch requires a large-memory solver.
%
% residuals contains the pointwise Fig. 2 comparisons in M0 units; peaks
% compares sampled experimental and model maxima and their times, with
% signed model-minus-experiment differences. traces contains the four
% raw complex shot signals and the complex 90-degree reference, indexed
% by echo time, gradient/orientation, and shot. The source does not give
% the RF widths or exact cycle phases; short rectangular pulses and an
% equivalent four-step coherence selection are used here.
%
% talos@spindynamics.org

function [residuals,peaks,traces]=ddf_barros_water(periods,points_per_wave,max_step,workers)

% Doped water at 9.4 T
sys.magnet=9.4;
sys.isotopes={'1H'};
sys.parallel={'processes',workers};
inter.zeeman.scalar={0};

% Measured spin relaxation and bulk transport
t_one=0.288;
t_two=0.250;
inter.relaxation={'t1_t2'};
inter.rlx_keep='diagonal';
inter.r1_rates={1/t_one};
inter.r2_rates={1/t_two};
inter.equilibrium='zero';
diffusivity=2.15e-9;
tau_d=0.098;
diameter=8e-3;

% Pulse and gradient settings from Fig. 2
delta=2e-3;
t_first=5e-3;
rf_width=10e-6;
grad_amp=[0.05 0.10 0.15 0.20];
inv_weight=[6.58 1.64 0.73 0.41];
direction=repelem([0 0 1; 1 0 0],4,1);
weights=[1 -1 1 -1]/4;

% Single-proton resonant rotating frame and complete Liouville basis
bas.formalism='sphten-liouv';
bas.approximation={'none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Equilibrium magnetisation from the reported dipolar time
gamma=spin('1H');
magn_eq=1/(spin_system.tols.mu0*gamma*tau_d);

% Restore unit longitudinal polarisation at the measured T1
rho_z=state(spin_system,'Lz','1H');
rho_eq=unit_state(spin_system)+rho_z;
relax=thermalize(spin_system,relaxation(spin_system),[],[],rho_eq,'IME');
detect=coil_state(spin_system,'L+','1H');

% Select simulated echo times and order the eight experimental series
time_axis=[18:20:598 612]'/1000;
signal=zeros(numel(time_axis),8);
first_order=zeros(size(signal));
shots=complex(zeros([size(signal) 4]));
references=complex(zeros(1,8));
curve_grad=repmat(grad_amp,1,2);
curve_weight=repmat(inv_weight,1,2);
curve_panel=repelem(["a" "b"],4);

% Keep only one large sphere model in memory at a time
curve_workers=workers*(periods>0);
parfor (k=1:8,curve_workers)

    % Set the physical extent and pitch from the gradient modulation wavelength
    axis_dir=direction(k,:);
    wave_num=1/sqrt(tau_d*diffusivity*curve_weight(k));
    wavelength=2*pi/wave_num;
    parameters=struct();
    parameters.spins={'1H'};
    parameters.offset=0;
    parameters.groups={1};
    parameters.frames=1;
    parameters.magnetisation=magn_eq;
    parameters.rho_ref=rho_z;
    parameters.diff=diffusivity;
    if periods>0

        % A plane grating with a spherical mean field
        parameters.npts=1+(periods*points_per_wave-1)*axis_dir;
        spacing=repmat(wavelength/points_per_wave,1,3);
        parameters.dims=parameters.npts.*spacing;
        parameters.mask=true(parameters.npts);
        parameters.deriv={'faces','periodic'};
        parameters.field=@(magn)ddf_field(magn,axis_dir,1/3);

    else

        % Voxelised sphere with vacuum outside and reflecting diffusion inside
        parameters.npts=repmat(ceil(diameter*points_per_wave/wavelength),1,3);
        parameters.dims=repmat(diameter,1,3);
        spacing=parameters.dims./parameters.npts;
        axis_pos=((1:parameters.npts(1))-(parameters.npts(1)+1)/2)*spacing(1);
        [xx,yy,zz]=ndgrid(axis_pos,axis_pos,axis_pos);
        parameters.mask=(xx.^2+yy.^2+zz.^2)<=(diameter/2)^2;
        parameters.deriv={'faces','reflecting'};
        grid_size=parameters.npts;
        symbol=ddf_bounded(grid_size,spacing);
        parameters.field=@(magn)ddf_cartesian(magn,grid_size,symbol);

    end

    % Homogeneous water and a volume-averaging receiver within the sample
    parameters.rho0_ph={double(parameters.mask)};
    parameters.rho0_st={rho_eq};
    parameters.coil_ph={double(parameters.mask)/nnz(parameters.mask)};
    parameters.coil_st={detect};
    parameters.rlx_ph={double(parameters.mask)};
    parameters.rlx_op={relax};

    % Calibrate against a separate gradient-free 90-degree readout
    calibration=parameters;
    calibration.magnetisation=0;
    calibration.rlx_ph={};
    calibration.rlx_op={};
    calibration.duration=rf_width;
    calibration.rf=pi/(2*rf_width);
    calibration.gradient=zeros(1,3);
    calibration.steps=1;
    calibration.acquire=true;
    references(k)=imaging(spin_system,@ddf_sequence,calibration);

    % Acquire all four transients before phase cycling and taking the magnitude
    parameters.echo_times=time_axis;
    parameters.t1=t_first;
    parameters.pulse_dur=rf_width;
    parameters.grad_dur=delta;
    parameters.enc_grad=wave_num*axis_dir/(gamma*delta);
    parameters.max_step=max_step;
    transients=imaging(spin_system,@crazed_echo,parameters);
    shots(:,k,:)=transients;
    signal(:,k)=abs(transients*weights.'/references(k));

    % Evaluate the published first-order, instantaneous-refocusing approximation
    rate=2*diffusivity*wave_num^2+1/t_one;
    angular=(3*axis_dir(3)^2-1)/2;
    first_order(:,k)=abs(angular)/(4*tau_d)*...
                     exp(-2*(diffusivity*wave_num^2*(t_first-delta/3)+t_first/t_two))*...
                     exp(-time_axis/t_two).*(-expm1(-rate*time_axis))/rate;

end

% Preserve the uncombined complex acquisitions and their calibration
traces.t2_s=time_axis;
traces.panel=curve_panel;
traces.gradient_T_m=curve_grad;
traces.shots=shots;
traces.references=references;
traces.weights=weights;

% Compare at digitised times and report signed peak and pointwise discrepancies
data_file=fullfile(fileparts(mfilename('fullpath')),'barros_fig2.csv');
residuals=readtable(data_file,'TextType','string');
residuals.model=zeros(height(residuals),1);
residuals.eq_one=zeros(height(residuals),1);
summary=zeros(8,12);
for k=1:8

    % Interpolate the two curves to the times of the open-circle data
    rows=(residuals.panel==curve_panel(k))&(residuals.gradient_T_per_m==curve_grad(k));
    times=residuals.t2_ms(rows);
    model=interp1(time_axis,signal(:,k),times/1000,'pchip','extrap');
    eq_one=interp1(time_axis,first_order(:,k),times/1000,'pchip','extrap');
    residuals.model(rows)=model;
    residuals.eq_one(rows)=eq_one;
    observed=residuals.signal(rows);
    [exp_peak,j]=max(observed);
    amplitude_unc=residuals.signal_unc(rows);
    time_unc=residuals.t2_unc_ms(rows);
    low=max(observed-amplitude_unc);
    high=max(observed+amplitude_unc);
    possible=(observed+amplitude_unc)>=low;
    [sim_peak,n]=max(model);
    summary(k,:)=[sqrt(mean((model-observed).^2)),...
                  sqrt(mean((eq_one-observed).^2)),...
                  exp_peak sim_peak sim_peak-exp_peak,...
                  times(j) times(n) times(n)-times(j) low high,...
                  min(times(possible)-time_unc(possible)),...
                  max(times(possible)+time_unc(possible))];

end

% Store signed residuals and display the eight separate comparisons
residuals.error=residuals.model-residuals.signal;
residuals.eq_one_error=residuals.eq_one-residuals.signal;
peaks=[table(curve_panel.',curve_grad.','VariableNames',{'panel','G_T_per_m'}),...
       array2table(summary,'VariableNames',{'rmse','eq_one_rmse','exp_peak','sim_peak',...
                                           'peak_error','exp_ms','sim_ms','peak_ms_error',...
                                           'exp_peak_low','exp_peak_high',...
                                           'exp_ms_low','exp_ms_high'})];
disp(peaks);

% Plot experimental points, simulations, and published Eq. 1 on identical axes
kfigure();
colours=lines(4);
tiledlayout(1,2);
for j=1:2

    % Each panel holds one gradient orientation relative to B0
    nexttile();
    hold on
    for k=1:4

        % Solid: production solver; dashed: Eq. 1; circles: experiment
        n=(j-1)*4+k;
        rows=(residuals.panel==curve_panel(n))&(residuals.gradient_T_per_m==curve_grad(n));
        plot(time_axis,signal(:,n),'Color',colours(k,:),'DisplayName',num2str(curve_grad(n)));
        plot(time_axis,first_order(:,n),'--','Color',colours(k,:),'HandleVisibility','off');
        plot(residuals.t2_ms(rows)/1000,residuals.signal(rows),'o','Color',colours(k,:),...
             'HandleVisibility','off');

    end
    kxlabel('$t_2$, s');
    kylabel('echo amplitude / $M_0$');
    orientations={'parallel to $B_0$','perpendicular to $B_0$'};
    ktitle(orientations{j});
    leg=klegend('Location','northeast');
    leg.Title.String='G, T/m';
    ylim([0 0.14]);
    kgrid

end

end


