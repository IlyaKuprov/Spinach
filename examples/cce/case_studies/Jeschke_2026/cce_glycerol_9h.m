% Conventional CCE convergence for CP-2 and CP-5 echoes of a nine-proton
% water/glycerol cluster (Fig. 1 of G. Jeschke, doi:10.21203/rs.3.rs-11846201/v1).
% Neither the cluster nor the field direction was specified. The AMBER
% candidate is the tightest neighbourhood in the 5-8 Angstrom shell about
% the all-atom centroid: site 22514 and its eight nearest shell neighbours.
%
% Only the two field angles were fitted, using every sixteenth CP-2 CCE-2
% sample. The maximum differences from the published full-cluster echoes
% (dashed; not fitted) are about 0.0014 for CP-2 and 0.00057 for CP-5.
% Dotted lines mark the experimental integral and 10% decay times.
% Coordinates and reference traces: J. Soetbeer and G. Jeschke,
% doi:10.5281/zenodo.24462323.
%
% Calculation time: about four minutes on 64 process workers.
%
% talos@spindynamics.org

function cce_glycerol_9h()

% Electron-centred proton coordinates and published full-cluster echoes
folder=fileparts(mfilename('fullpath'));
sites=readmatrix(fullfile(folder,'glycerol_9h_sites.csv'));
published=readmatrix(fullfile(folder,'glycerol_9h_exact.csv'));

% All point dipoles in the ten-spin system, with no distance screening
sys.magnet=1.241;
sys.isotopes=[{'E'} repmat({'1H'},1,9)];
inter.coordinates=num2cell([0 0 0; sites(:,2:4)],2);
sys.tols.prox_cutoff=inf;
sys.tols.cce_atol=1e-3;
sys.tols.cce_mem=2^30;
sys.parallel={'processes',64};
sys.output='hush';

% Spinach housekeeping
spin_system=create(sys,inter);

% High-field electron coherence and ideal refocusing on the total-time axis
parameters.observed=1;
parameters.transition=struct('spins',1,'ms',[1/2 -1/2]);
parameters.orientation=deg2rad([0 -37.89182544 -0.45902059]);
parameters.cce.approximation='projected';
parameters.cce.order=9;
times=linspace(0,40e-6,1024);
pulses=[2 5];

% Split the independent echo times evenly between the available workers
edges=round(linspace(0,numel(times),poolsize()+1));
blocks=mat2cell(times,1,diff(edges));

% Experimental Tdec and ten-percent crossings in microseconds
decay_times=[11.21 15.23;...
             25.10 37.30];

% Compute the expansion once per pulse count and collect all nine orders
kfigure('Position',[100 100 1150 460]);
tiledlayout(1,2,'TileSpacing','compact');
for n=1:numel(pulses)

    % Set the number of refocusing pulses for all time blocks
    parameters.nloops=pulses(n);
    echoes=cell(size(blocks));
    parfor k=1:numel(blocks)

        % Retain SzIz hyperfine and secular proton dipoles in every subset
        local=parameters;
        local.times=blocks{k};
        [~,details]=clexpn(spin_system,@cpmg_echo,local,'nmr');
        echoes{k}=reshape(real(details.reduction.by_order(:,:,2:10)),[],9);

    end

    % Join the cumulative-order echoes in acquisition order
    curves=vertcat(echoes{:});

    % Compare the partial products with the exact and published echoes
    nexttile(); hold on;
    colororder(turbo(8));
    plot(1e6*times,curves(:,1:8),'LineWidth',1);
    plot(1e6*times,curves(:,9),'k-','LineWidth',2);
    plot(published(:,1),published(:,n+1),'k--','LineWidth',1.5);
    xline(decay_times(n,1),':','$T_{dec}$','Interpreter','latex');
    xline(decay_times(n,2),':','$T_{10\%}$','Interpreter','latex');

    % Label each sequence on the same total-duration axis
    xlim([0 40]);
    kxlabel('Total echo time / $\mu$s');
    kylabel('Normalised echo amplitude');
    ktitle(sprintf('CP-%d (inferred cluster and field)',pulses(n)));
    if n==1
        klegend([("CCE-"+(1:8)) "AMBER full cluster" "Published full cluster"],...
                'Location','southwest','NumColumns',2);
    end

end

end

% #NHEAD #NWIKI

