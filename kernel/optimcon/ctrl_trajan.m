% Diagnostic plotting function for optimal control module. Plots
% trajectory and control pulse analysis. Syntax:
%
%     ctrl_trajan(spin_system,waveform,traj_data,fidelities)
%
% Parameters:
%
%    waveform   - one row per control, with N rectangle values
%                 or N+1 trapezium nodes for N intervals; only
%                 phase, amplitude, frequency, and spectrogram
%                 plots require successive X/Y row pairs
%
%    traj_data  - one cell per positive-weight case, or one
%                 cell with the weighted mean forward trajectory
%                 computed before analysis when control.traj_opts
%                 contains 'average'
%
%    fidelities - one fidelity per positive-weight case
%
% Note: this function is called internally by the optimal cont-
%       rol module, you should not be calling it directly. All
%       settings should be specified in the call to optimcon.m
%       when the optimal control problem is set up.
%
% david.goodwin@inano.au.dk
% ilya.kuprov@weizmann.ac.il
% m.keitel@soton.ac.uk
%
% <https://spindynamics.org/wiki/index.php?title=ctrl_trajan.m>

function ctrl_trajan(spin_system,waveform,traj_data,fidelities)

% If no plotting is needed, exit
if isempty(spin_system.control.plotting), return; end

% Check consistency
grumble(spin_system,waveform,traj_data,fidelities);

% Trajectory is not plotted, that key exists to trigger a trajectory return
spin_system.control.plotting=setdiff(spin_system.control.plotting,{'trajectory'});

% Count the plots
n_plots=numel(spin_system.control.plotting);

% Exit if nothing to plot
if n_plots==0, return; end

% Find out how many plot panels are needed
if ismember('spectrogram',spin_system.control.plotting)
    n_plots=n_plots+size(waveform,1)/2-1;
end
if ismember('time_by_slice',spin_system.control.plotting)
    n_plots=n_plots-1;
end
if n_plots>3
    n_plots_y=ceil(n_plots/2); n_plots_x=2;
else
    n_plots_y=n_plots; n_plots_x=1;
end
current_plot=1;

% Get a figure without stealing focus
try
    set(groot,'CurrentFigure',1); clf;
catch
    kfigure; set(groot,'CurrentFigure',1);
    scale_figure([0.90*n_plots_y 0.70*n_plots_x]);
end

% Plot spectrograms for as long as timing grid permits
if ismember('spectrogram',spin_system.control.plotting)

    % Count uniform slices
    last_slice_to_plot=1; % Move to optimcon.m
    for n=1:numel(spin_system.control.pulse_dt)
        if spin_system.control.pulse_dt(n)==...
           spin_system.control.pulse_dt(1)
            last_slice_to_plot=n;
        else
            break;
        end
    end

    % Refuse when too few
    if last_slice_to_plot<5
        error('spectrograms need at least five equal duration slices.');
    end
    
    % Truncate the timing grid for spectrogram plotting
    timing_grid=spin_system.control.pulse_dt(1:last_slice_to_plot);

    % Get the sampling rate
    sampl_rate=1/spin_system.control.pulse_dt(1);

    % Loop over channel pairs
    for n=1:(size(waveform,1)/2)

        % Set the current plot
        subplot(n_plots_x,n_plots_y,current_plot);

        % Get the complex channel waveform
        cplx_ch_wf=    waveform(2*n-1,1:last_slice_to_plot)...
                   -1i*waveform(2*n  ,1:last_slice_to_plot);

        % Mirror replication at the edges
        padded_wf=[fliplr(cplx_ch_wf) cplx_ch_wf fliplr(cplx_ch_wf)];

        % Optimal spectrogram settings
        n_slices=numel(timing_grid);
        window_size=min(n_slices,ceil(sqrt(2*n_slices)));
        window_step=max(1,ceil(window_size/4));
        window_overlap=window_size-window_step;
        n_freq_bins=2*window_size;

        % Get the spectrogram at the optimal visually informative settings
        [st_fft,f_axis,t_axis]=spectrogram(padded_wf,window_size,window_overlap,...
                                           n_freq_bins,sampl_rate,'yaxis','center');

        % Account for the replicas
        t_axis=t_axis-sum(timing_grid);
        
        % Interpret phase as hue and amplitude as value in HSV 
        phi=atan2(real(st_fft),imag(st_fft)); phi=(phi+pi)/(2*pi); 
        amp=abs(st_fft); amp=amp/max(amp,[],'all');

        % Ignore hue and saturation for now, IK could not figure out how to unwrap phases
        hsv=cat(3,ones(size(phi)),ones(size(phi)),amp);

        % Plot the spectrogram
        image(t_axis,f_axis,hsv2rgb(hsv)); box off;
        ktitle(['channels ' num2str(2*n-1) ',' num2str(2*n)]);
        set(gca,'YDir','normal','TickDir','out'); kbox;
        kylabel('frequency offset, Hz'); 
        kxtickfix; kytickfix; 
        
        % Warn the user when the time axis is truncated
        if last_slice_to_plot==numel(spin_system.control.pulse_dt)
            kxlabel('time, seconds');
        else
            kxlabel('time, s (truncated)');
        end

        % Physically relevant time interval
        xlim([0 sum(timing_grid)]);

        % Increment plot number
        current_plot=current_plot+1;

        % Disable the toolbar
        ax=gca; ax.Toolbar=[];

    end

end

% Decide the time axis
if ismember('time_by_slice',spin_system.control.plotting)

    % Slice count axis
    t_axis=0:numel(spin_system.control.pulse_dt);
    t_axis_label='waveform slice number';

else

    % Wall clock time axis
    t_axis=[0 cumsum(spin_system.control.pulse_dt)];
    t_axis_label='time, seconds';

end

% Apply the average power for plotting
average_power=mean(spin_system.control.pwr_levels);

% Adapt to the integrator type
switch spin_system.control.integrator
    
    case 'rectangle'

        % Maximum absolute component integral over constant slices
        max_nut=max(abs(spin_system.control.pulse_dt.*waveform),[],'all');
        max_nut=180*average_power*max_nut/pi;
        
        % An extra point at the end for stairs plot
        waveform=average_power*[waveform waveform(:,end)];

    case 'trapezium'
        
        % Maximum absolute component integral over linear slices
        medians=(waveform(:,2:end)+...
                 waveform(:,1:(end-1)))/2;
        max_nut=max(abs(spin_system.control.pulse_dt.*medians),[],'all');
        max_nut=180*average_power*max_nut/pi;

        % Just apply the power level
        waveform=average_power*waveform;

end

% Compute upper and lower power bounds
lower_bound=spin_system.control.l_bound*average_power;
upper_bound=spin_system.control.u_bound*average_power;

% Match the stairs plot extension
if strcmp(spin_system.control.integrator,'rectangle')&&(~isscalar(lower_bound))
    lower_bound=[lower_bound lower_bound(:,end)];
end
if strcmp(spin_system.control.integrator,'rectangle')&&(~isscalar(upper_bound))
    upper_bound=[upper_bound upper_bound(:,end)];
end

% Plot Cartesian controls
if ismember('xy_controls',spin_system.control.plotting)
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot);
    
    % Adapt to the integrator type
    switch spin_system.control.integrator
        
        case 'trapezium'

            % Linear interpolation between nodes
            p=plot(t_axis',waveform'/(2*pi));

        case 'rectangle'
            
            % Stairs plot of constant intervals
            p=stairs(t_axis',waveform'/(2*pi));

        otherwise

            % Complain and bomb out
            error('unknown integrator.');

    end

    % Plot with predictable colours
    for n=1:numel(p)
        p(n).Color=hsv2rgb([n/numel(p) 0.75 0.75]);
    end
       
    % Compute axis limits
    x_lower=0; x_upper=max(t_axis);
    y_lower=min([waveform(:); lower_bound(:)-0.05*abs(lower_bound(:))])/(2*pi);
    y_upper=max([waveform(:); upper_bound(:)+0.05*abs(upper_bound(:))])/(2*pi);

    % Set axis limits
    xlim('tight'); ylim([y_lower y_upper]);
    
    % Draw power bounds
    if isscalar(lower_bound)
        fb_pwr=refline([0 lower_bound/(2*pi)]);
        set(fb_pwr,'Color','k','LineStyle','--','HandleVisibility','off');
    else
        hold on;
        switch spin_system.control.integrator
            case 'trapezium'
                fb_pwr=plot(t_axis',lower_bound'/(2*pi));
            case 'rectangle'
                fb_pwr=stairs(t_axis',lower_bound'/(2*pi));
            otherwise
                error('unknown integrator.');
        end
        set(fb_pwr,'Color','k','LineStyle','--','HandleVisibility','off');
    end
    if isscalar(upper_bound)
        cb_pwr=refline([0 upper_bound/(2*pi)]);
        set(cb_pwr,'Color','k','LineStyle','--','HandleVisibility','off');
    else
        hold on;
        switch spin_system.control.integrator
            case 'trapezium'
                cb_pwr=plot(t_axis',upper_bound'/(2*pi));
            case 'rectangle'
                cb_pwr=stairs(t_axis',upper_bound'/(2*pi));
            otherwise
                error('unknown integrator.');
        end
        set(cb_pwr,'Color','k','LineStyle','--','HandleVisibility','off');
    end

    % Set labels and title
    control_labels=cell(1,size(waveform,1));
    for n=1:size(waveform,1)
        control_labels{n}=int2str(n);
    end
    
    % Legend, labels, and the grid
    klegend(control_labels,'Location','Best');
    kxlabel(t_axis_label); ktitle('controls');
    kylabel('nominal mean-power value, Hz');
    kgrid; kxtickfix; kytickfix;

    % Report the maximum absolute integrated control component at mean power in degrees
    text(x_lower+0.05*(x_upper-x_lower),...
         y_lower+0.075*(y_upper-y_lower),...
         ['Max. absolute component integral at mean power = ' ...
         num2str(max_nut,3) ' deg.'],...
         'Interpreter','latex');

    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Get phases and amplitudes
if ismember('phi_controls',spin_system.control.plotting)||...
   ismember('amp_controls',spin_system.control.plotting)
    
    % Preallocate phase and amplitude arrays
    amp_profile=zeros(size(waveform,1)/2,size(waveform,2));
    phi_profile=zeros(size(waveform,1)/2,size(waveform,2));
    
    % Fill the arrays
    for n=1:(size(waveform,1)/2)
        [amp_profile(n,:),...
         phi_profile(n,:)]=cartesian2polar(waveform(2*n-1,:),...
                                           waveform(2*n,:));
    end
    
end

% Control channel pair phases
if ismember('phi_controls',spin_system.control.plotting)
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot);
    
    % Adapt to the integrator type
    switch spin_system.control.integrator
        
        case 'trapezium'

            % Linear interpolation between nodes
            p=plot(t_axis',wrapTo2Pi(phi_profile'));

        case 'rectangle'
            
            % Stairs plot of constant intervals
            p=stairs(t_axis',wrapTo2Pi(phi_profile'));

        otherwise

            % Complain and bomb out
            error('unknown integrator type.');

    end

    % Plot with predictable colours
    for n=1:numel(p)
        p(n).Color=hsv2rgb([n/numel(p) 0.75 0.75]);
    end
       
    % Set labels and title
    control_labels=cell(1,size(waveform,1)/2);
    for k=1:(size(waveform,1)/2)
        control_labels{k}=['Ch ' int2str(2*k-1) ',' int2str(2*k)];
    end
    
    % Legend, labels, and the grid
    klegend(control_labels,'Location','Best');
    kxlabel(t_axis_label); ktitle('control phases');
    kylabel('phase, radians'); kgrid; kytickfix;
    
    % Custom axis limits and ticks
    xlim('tight'); ylim([0 2*pi]); yticks(0:pi/2:2*pi);
    yticklabels({'$0$','$0.5\pi$','$\pi$','$1.5\pi$','$2\pi$'});

    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot control channel pair amplitudes
if ismember('amp_controls',spin_system.control.plotting)
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot);
    
    % Adapt to the integrator type
    switch spin_system.control.integrator
        
        case 'trapezium'

            % Linear interpolation between nodes
            hold off; p=plot(t_axis',amp_profile'/(2*pi));

        case 'rectangle'
            
            % Stairs plot of constant intervals
            hold off; p=stairs(t_axis',amp_profile'/(2*pi));

        otherwise

            % Complain and bomb out
            error('unknown integrator type.');

    end

    % Plot with predictable colours
    for n=1:numel(p)
        p(n).Color=hsv2rgb([n/numel(p) 0.75 0.75]);
    end
    
    % Determine the amplitude bound
    if ismember('SNSA',spin_system.control.penalties)
        amp_bound=max(abs(upper_bound(:)));
    else
        amp_bound=max([sqrt(2)*abs(upper_bound(:)); ...
                       sqrt(2)*abs(lower_bound(:))]);
    end
    
    % Axis limits with approproate padding of the Y axis
    xlim('tight'); ylim([0 max([max(amp_profile(:)) 1.05*amp_bound])]/(2*pi));

    % Draw power bound
    max_amp=refline([0 amp_bound/(2*pi)]);
    set(max_amp,'Color','k','LineStyle','--');
    
    % Set labels and title
    control_labels=cell(1,size(waveform,1)/2);
    for k=1:(size(waveform,1)/2)
        control_labels{k}=['Ch ' int2str(2*k-1) ',' int2str(2*k)];
    end
    
    % Legend, labels, and the grid
    klegend(control_labels,'Location','Best');
    kxlabel(t_axis_label); ktitle('control moduli');
    kylabel('nominal mean-power value, Hz');
    kgrid; kytickfix; 
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot inst. freqs for as long as timing grid permits
if ismember('frq_controls',spin_system.control.plotting)

    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot);

    % Count uniform slices
    last_slice_to_plot=1; % Move to optimcon.m
    for n=1:numel(spin_system.control.pulse_dt)
        if spin_system.control.pulse_dt(n)==...
                spin_system.control.pulse_dt(1)
            last_slice_to_plot=n;
        else
            break;
        end
    end

    % Refuse when too few
    if last_slice_to_plot<5
        error('instantaneous frequencies need at least five equal duration slices.');
    end

    % Get the time grid stepping
    dt=spin_system.control.pulse_dt(1);

    % Set half-window to the geometric mean of one slice and pulse duration
    win_half=ceil(sqrt(last_slice_to_plot));

    % Count the local least-squares averaging window
    npoints=min(last_slice_to_plot,2*win_half+1);
    if mod(npoints,2)==0, npoints=npoints-1; end

    % Set the local polynomial order
    poly_order=min(3,npoints-2);

    % Preallocate the instantaneous frequency array
    frq_profile=zeros(size(waveform,1)/2,last_slice_to_plot);

    % Fill the array
    for n=1:(size(waveform,1)/2)

        % Get the complex channel waveform
        cplx_ch_wf=    waveform(2*n-1,1:last_slice_to_plot)...
                   -1i*waveform(2*n  ,1:last_slice_to_plot);

        % Compute the instantaneous frequency profile
        frq_profile(n,:)=inst_freq(cplx_ch_wf,dt,npoints,poly_order,0);

    end

    % Plot with predictable colours
    p=plot(t_axis(1:last_slice_to_plot)',frq_profile');
    for n=1:numel(p)
        p(n).Color=hsv2rgb([n/numel(p) 0.75 0.75]);
    end

    % Set labels and title
    control_labels=cell(1,size(waveform,1)/2);
    for k=1:(size(waveform,1)/2)
        control_labels{k}=['Ch ' int2str(2*k-1) ',' int2str(2*k)];
    end

    % Legend, frequency axis label, and the grid
    klegend(control_labels,'Location','Best');
    kxlabel(t_axis_label); ktitle('inst. frequencies');
    kylabel('frequency, Hz'); kgrid; kytickfix; 

    % Increment plot number
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];

end

% Plot correlation orders
if ismember('correlation_order',spin_system.control.plotting)

    % Disallow Zeeman formalisms
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv',...
                                           'zeeman-wavef'})
        error('trajectory analysis is not available in Zeeman formalisms, use sphten-liouv.');
    end
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot); hold off;
    
    % Loop over the ensemble
    for n=1:numel(traj_data)
        
        % Pull out a trajectory
        trajectory=traj_data{n}.forward;
        
        % Trace over the spatial degrees of freedom
        spn_dim=spin_system.bas.offsets(end);
        spc_dim=size(trajectory,1)/spn_dim;
        trajectory=fpl2rho(trajectory,spc_dim);
        
        % Call trajectory analysis
        trajan(spin_system,trajectory,'correlation_order',t_axis); hold on;
        
    end
    
    % Update the axes and set padded limits
    kxlabel(t_axis_label); xlim tight; ylim padded;
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot coherence orders
if ismember('coherence_order',spin_system.control.plotting)

    % Disallow Zeeman formalisms
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv',...
                                           'zeeman-wavef'})
        error('trajectory analysis is not available in Zeeman formalisms, use sphten-liouv.');
    end
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot); hold off;
    
    % Loop over the ensemble
    for n=1:numel(traj_data)
        
        % Pull out a trajectory
        trajectory=traj_data{n}.forward;
        
        % Trace over the spatial degrees of freedom
        spn_dim=spin_system.bas.offsets(end);
        spc_dim=size(trajectory,1)/spn_dim;
        trajectory=fpl2rho(trajectory,spc_dim);
        
        % Call trajectory analysis
        trajan(spin_system,trajectory,'coherence_order',t_axis); hold on;
        
    end
    
    % Update the axes and set padded limits
    kxlabel(t_axis_label); xlim tight; ylim padded;
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot local probability densities
if ismember('local_each_spin',spin_system.control.plotting)

    % Disallow Zeeman formalisms
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv',...
                                           'zeeman-wavef'})
        error('trajectory analysis is not available in Zeeman formalisms, use sphten-liouv.');
    end
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot); hold off;
    
    % Loop over the ensemble
    for n=1:numel(traj_data)
        
        % Pull out a trajectory
        trajectory=traj_data{n}.forward;
        
        % Trace over the spatial degrees of freedom
        spn_dim=spin_system.bas.offsets(end);
        spc_dim=size(trajectory,1)/spn_dim;
        trajectory=fpl2rho(trajectory,spc_dim);
        
        % Call trajectory analysis
        trajan(spin_system,trajectory,'local_each_spin',t_axis); hold on;
        
    end
    
    % Update the axes and set padded limits
    kxlabel(t_axis_label); xlim tight; ylim padded;
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot total probability densities
if ismember('total_each_spin',spin_system.control.plotting)

    % Disallow Zeeman formalisms
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv',...
                                           'zeeman-wavef'})
        error('trajectory analysis is not available in Zeeman formalisms, use sphten-liouv.');
    end
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot); hold off;
    
    % Loop over the ensemble
    for n=1:numel(traj_data)
        
        % Pull out a trajectory
        trajectory=traj_data{n}.forward;
        
        % Trace over the spatial degrees of freedom
        spn_dim=spin_system.bas.offsets(end);
        spc_dim=size(trajectory,1)/spn_dim;
        trajectory=fpl2rho(trajectory,spc_dim);
        
        % Call trajectory analysis
        trajan(spin_system,trajectory,'total_each_spin',t_axis); hold on;
        
    end
    
    % Update the axes and set padded limits
    kxlabel(t_axis_label); xlim tight; ylim padded;
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot populations of the Zeeman energy levels
if ismember('level_populations',spin_system.control.plotting)

    % Disallow Zeeman formalisms
    if ismember(spin_system.bas.formalism,{'zeeman-hilb','zeeman-liouv',...
                                           'zeeman-wavef'})
        error('trajectory analysis is not available in Zeeman formalisms, use sphten-liouv.');
    end
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot); hold off;
    
    % Loop over the ensemble
    for n=1:numel(traj_data)
        
        % Pull out a trajectory
        trajectory=traj_data{n}.forward;
        
        % Trace over the spatial degrees of freedom
        spn_dim=spin_system.bas.offsets(end);
        spc_dim=size(trajectory,1)/spn_dim;
        trajectory=fpl2rho(trajectory,spc_dim);
        
        % Call trajectory analysis
        trajan(spin_system,trajectory,'level_populations',t_axis); hold on;
        
    end
    
    % Update the axes and set padded limits
    kxlabel(t_axis_label); xlim tight; ylim padded;
    
    % Increment plot counter
    current_plot=current_plot+1;

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];
    
end

% Plot robustness
if ismember('robustness',spin_system.control.plotting)
    
    % Set the current plot
    subplot(n_plots_x,n_plots_y,current_plot);
    
    % Plot fidelity histogram
    h=histogram(fidelities(:),ceil(sqrt(numel(fidelities))),...
                'normalization','pdf'); h.EdgeColor='none';
    ktitle('active ensemble (unweighted)'); kxlabel('fidelity'); kgrid;
    kylabel('prob. density'); kytickfix; 

    % Get histogram range + 10% margin
    edge_val=1.1*max(abs(fidelities),[],'all');
    if edge_val>0
        xlim([-edge_val, +edge_val]);
    end

    % Report fidelity stats
    text(0.050,0.875,{['$\mu = '    num2str(mean(fidelities),4) '$'],...
                      ['$\sigma = ' num2str(std(fidelities),4)  '$']},...
                       'Interpreter','latex','Units','normalized');

    % Disable the toolbar
    ax=gca; ax.Toolbar=[];

end

% Flush the graphics
drawnow();

end

% Consistency enforcement
function grumble(spin_system,waveform,traj_data,fidelities)
if (~isnumeric(waveform))||(~isreal(waveform))
    error('waveform must be a real numerical array.');
end
if ~iscell(traj_data)
    error('traj_data must be a cell array of data structures.');
end
if (~isnumeric(fidelities))||(~isreal(fidelities))
    error('fidelities must be a real numerical array.');
end
if ismember('spectrogram',spin_system.control.plotting)
    if ~(mod(size(waveform,1),2)==0)
        error('spectrograms require an even number of control channels.');
    end
end
if ismember('frq_controls',spin_system.control.plotting)
    if ~(mod(size(waveform,1),2)==0)
        error('instantaneous frequency plots require an even number of control channels.');
    end
end
if ismember('phi_controls',spin_system.control.plotting)
    if ~(mod(size(waveform,1),2)==0)
        error('phase plots require an even number of control channels.');
    end
end
if ismember('amp_controls',spin_system.control.plotting)
    if ~(mod(size(waveform,1),2)==0)
        error('amplitude plots require an even number of control channels.');
    end
end
end

% If you can't explain it simply, you don't
% understand it well enough.
%
% Albert Einstein

