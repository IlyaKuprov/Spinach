% Trajectory analysis function. Plots the time dependence of the densi-
% ty matrix norm, partitioned into user-specified property classes. See
%        
%              http://dx.doi.org/10.1016/j.jmr.2013.02.012
%
% for further information. Syntax:
%
%              trajan(spin_system,traj,property,time_axis)
%
% Parameters:
%
%     traj       - a stack of state vectors of any length. The
%                  number of rows in the trajectory array must
%                  match the number of states in the basis.
%
%     property   - if set to 'correlation_order', returns the
%                  time dependence of the total populations of
%                  one-spin, two-spin, three-spin, etc. corre-
%                  lations in the system.
%
%                  if set to 'coherence_order', returns the ti-
%                  me dependence of different orders of coheren-
%                  ce in the system, where a coherence order is
%                  defined as the sum of projection quantum num-
%                  bers in the spherical tensor representation
%                  of each state.
%
%                  if set to 'total_each_spin', returns the ti-
%                  me dependence of total state space populati-
%                  on that involves each individual spin in the
%                  system in any way (all local populations and
%                  coherences of the spin as well as all of its 
%                  correlations to all third party spins).
%
%                  if set to 'local_each_spin', returns the ti-
%                  me dependence of the population of the sub-
%                  space of states that are local to each indi-
%                  vidual spin and do not involve any correla-
%                  tions to other spins in the system.
%
%                  if set to 'level_populations', returns the
%                  populations of the Zeeman energy levels.
%
%      time_axis - (optional) user specified time axis, a row 
%                  vector of time positions of each state vec-
%                  tor in the trajectory array.
%
% The trajectory would usually come out of the evolution.m run from a
% given starting point under a given Liouvillian.
%
% Outputs:
%
%     this function writes into the current figure
%
% Note: this function is only applicable to the trajectories recorded
%       in sphten-liouv formalism.
%
% Note: unit state population is ignored except for level_populations.
%
% gareth.charnock@oerc.ox.ac.uk
% ilya.kuprov@weizmann.ac.il
% ledwards@cbs.mpg.de
%
% <https://spindynamics.org/wiki/index.php?title=trajan.m>

function trajan(spin_system,traj,property,time_axis)

% Check the input
if ~exist('time_axis','var'), time_axis=[]; end
grumble(spin_system,traj,property,time_axis);

% Project out unit state
if ~strcmp(property,'level_populations')
    traj(spin_system.bas.offsets(1:end-1)+1,:)=0;
end

% Determine how to proceed
switch property
    
    case 'correlation_order'
        
        % Determine the correlation order of each state
        correlation_orders=vertcat(spin_system.bas.tot_cord{:});
        
        % Find out which correlation orders are present
        unique_corr_orders=unique(correlation_orders);
        
        % Eliminate zero-spin order
        unique_corr_orders=setdiff(unique_corr_orders,0);
        
        % Preallocate the norm trajectory array
        result=zeros(numel(unique_corr_orders),size(traj,2));
        
        % Loop over the unique correlation orders that are present
        for n=1:numel(unique_corr_orders)
            
            % Find the subspace of the given correlation order
            subspace_mask=(correlation_orders==unique_corr_orders(n));
            
            % Get the part of the trajectory belonging to the subspace
            subspace_trajectory=traj(subspace_mask,:);
            
            % Get the norm of the trajectory
            result(n,:)=sqrt(sum(subspace_trajectory.*conj(subspace_trajectory),1));
            
        end
        
        % Create a legend
        legend_text=cell(numel(unique_corr_orders),1);
        for n=1:numel(unique_corr_orders)
            legend_text{n}=[num2str(unique_corr_orders(n)) '-spin'];
        end
        
        % Create labels
        label_text='correlation order amplitude';
        title_text='correlation orders';

        % Compute Y axis extents
        max_val=max(result,[],'all');
        y_axis_extents=[-0.05*max_val 1.05*max_val];
        
    case 'coherence_order'
        
        % Determine the coherence order of each state
        coherence_orders=vertcat(spin_system.bas.tot_proj{:});
        
        % Find out which coherence orders are present
        unique_coh_orders=unique(coherence_orders);
        
        % Preallocate the norm trajectory array
        result=zeros(numel(unique_coh_orders),size(traj,2));
        
        % Loop over the unique coherence orders that are present
        for n=1:numel(unique_coh_orders)
            
            % Find the subspace of the given coherence order
            subspace_mask=(coherence_orders==unique_coh_orders(n));
            
            % Get the part of the trajectory belonging to the subspace
            subspace_trajectory=traj(subspace_mask,:);
            
            % Get the norm of the trajectory
            result(n,:)=sqrt(sum(subspace_trajectory.*conj(subspace_trajectory),1));
            
        end
        
        % Create a legend
        legend_text=cell(numel(unique_coh_orders),1);
        for n=1:numel(unique_coh_orders)
            legend_text{n}=['$' num2str(unique_coh_orders(n)) '$'];
        end
        
        % Create labels
        label_text='coherence order amplitude';
        title_text='coherence orders';

        % Compute Y axis extents
        max_val=max(result,[],'all');
        y_axis_extents=[-0.05*max_val 1.05*max_val];
        
    case 'total_each_spin'
        
        % Preallocate the norm trajectory array
        result=zeros(spin_system.comp.nspins,size(traj,2));
        
        % Loop over spins in the system
        for n=1:spin_system.comp.nspins
            
            % Find the subspace of states that involve the current spin
            s=which_subst(spin_system,n);
            k=(spin_system.chem.parts{s}==n);
            subspace_mask=spin_system.bas.offsets(s)+...
                          find(spin_system.bas.basis{s}(:,k)~=0);
            
            % Get the part of the trajectory belonging to the subspace
            subspace_trajectory=traj(subspace_mask,:);
            
            % Get the norm of the trajectory
            result(n,:)=sqrt(sum(subspace_trajectory.*conj(subspace_trajectory),1));
            
        end
        
        % Create a legend
        legend_text=cell(spin_system.comp.nspins,1);
        for n=1:spin_system.comp.nspins

            % Include the spin label when available
            if ~isempty(spin_system.comp.labels{n})

                % User-specified labels if available
                legend_text{n}=spin_system.comp.labels{n};

            else

                % Otherwise isotopes and numbers
                legend_text{n}=[spin_system.comp.isotopes{n} ' (' num2str(n) ')'];

            end

        end
        
        % Create labels
        label_text='density touching each spin';
        title_text='spin populations';

        % Compute Y axis extents
        max_val=max(result,[],'all');
        y_axis_extents=[-0.05*max_val 1.05*max_val];
        
    case 'local_each_spin'
        
        % Preallocate the norm trajectory array
        result=zeros(spin_system.comp.nspins,size(traj,2));
        
        % Loop over spins in the system
        for n=1:spin_system.comp.nspins
            
            % Find the subspace of states that are local to current spin
            s=which_subst(spin_system,n);
            k=(spin_system.chem.parts{s}==n);
            subspace_mask=spin_system.bas.offsets(s)+...
                          find((spin_system.bas.basis{s}(:,k)~=0)&...
                               (spin_system.bas.tot_cord{s}==1));
            
            % Get the part of the trajectory belonging to the subspace
            subspace_trajectory=traj(subspace_mask,:);
            
            % Get the norm of the trajectory
            result(n,:)=sqrt(sum(subspace_trajectory.*conj(subspace_trajectory),1));
            
        end
        
        % Create a legend
        legend_text=cell(spin_system.comp.nspins,1);
        for n=1:spin_system.comp.nspins

            % Include the spin label when available
            if ~isempty(spin_system.comp.labels{n})

                % User-specified labels if available
                legend_text{n}=spin_system.comp.labels{n};

            else

                % Otherwise isotopes and numbers
                legend_text{n}=[spin_system.comp.isotopes{n} ' (' num2str(n) ')'];
                
            end

        end
        
        % Create labels
        label_text='density local to each spin';
        title_text='spin populations';

        % Compute Y axis extents
        max_val=max(result,[],'all');
        y_axis_extents=[-0.05*max_val 1.05*max_val];
        
    case 'level_populations'
        
        % Move trajectory into the Zeeman basis set
        traj=sphten2zeeman(spin_system)*traj;

        % Find the Hilbert dimensions and offsets of each substance
        nlevels=cellfun(@(spins)prod(spin_system.comp.mults(spins)),spin_system.chem.parts);
        hilb_offsets=[0 cumsum(nlevels)];
        liouv_offsets=[0 cumsum(nlevels.^2)];
        
        % Preallocate population dynamics array
        result=zeros(sum(nlevels),size(traj,2));
        
        % Extract the populations
        for s=1:spin_system.bas.nsubst
            rows=liouv_offsets(s)+(1:nlevels(s)+1:nlevels(s)^2);
            result(hilb_offsets(s)+(1:nlevels(s)),:)=real(traj(rows,:))/nlevels(s);
        end
        
        % Create labels
        label_text='energy level populations';
        title_text='level populations';

        % Compute Y axis extents
        max_val=max(result,[],'all');
        min_val=min(result,[],'all');
        if max_val==min_val

            % Pad a flat trajectory so that the axis limits differ
            pad=max(0.05*abs(max_val),1e-6);
            y_axis_extents=[max_val-pad max_val+pad];

        else

            % Leave a five per cent margin at each end
            y_axis_extents=[min_val-0.05*(max_val-min_val)
                            max_val+0.05*(max_val-min_val)];

        end

    otherwise
        
        % Complain and bomb out
        error('unknown property.');
        
end

% Set plot option
if exist('time_axis','var')&&(~isempty(time_axis))
    
    % Plot with time axis supplied
    p=plot(time_axis,result');  
      
else
    
    % Plot with point axis
    p=plot(result'); kxlabel('trajectory point');   
    
end

% Plot with predictable colours
for n=1:numel(p) 
    p(n).Color=hsv2rgb([n/numel(p) 0.75 0.75]);  
end

% Do not redraw the legend (expensive)
if exist('legend_text','var')&&isempty(gca().Legend)  
    klegend(gca,legend_text,'Location','Best',...
                            'AutoUpdate','off');  
end

% Set Y axis label and axis scaling
kylabel(label_text); ylim(y_axis_extents); xlim tight;

% Set the title and the grid
ktitle(title_text); kgrid;

end

% Consistency enforcement
function grumble(spin_system,trajectory,property,time_axis)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv'})
    error('trajectory analysis is only available for sphten-liouv formalism.');
end
if ~isnumeric(trajectory)
    error('trajectory should be an array of doubles.');
end
if size(trajectory,1)~=spin_system.bas.offsets(end)
    error('trajectory dimension should match basis dimension.');
end
if (~isempty(property))&&((~ischar(property))||...
   (~ismember(property,{'correlation_order','coherence_order',...
                        'total_each_spin','local_each_spin','level_populations'})))
    error('unknown property, see the header of trajan.m function.');
end
if (~isempty(time_axis))&&...
   ((~isnumeric(time_axis))||(~isreal(time_axis))||(~isrow(time_axis))||...
    (numel(time_axis)~=size(trajectory,2)))
    error('time_axis must be a real row vector with one element for each trajectory column.');
end
end

% And this is the whole shabby secret: to some men, the sight of
% an achievement is a reproach, a reminder that their own lives 
% are irrational, and that there is no loophole - no escape from
% reason and reality.
%
% Ayn Rand

