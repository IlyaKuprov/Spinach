% Convergence of the local cluster correlation expansion for CP-2 and
% CP-3 echoes of D-mNOPEG in 1:1 (v/v) water/glycerol glass. Fig. 2 of
% G. Jeschke, Quantitative Simulation of Dynamical Decoupling by Local
% Cluster Correlation Expansion, doi:10.21203/rs.3.rs-11846201/v1.
%
% The AMBER and OPLS boxes, measured echoes, and stretched-exponential
% fits are from J. Soetbeer and G. Jeschke, doi:10.5281/zenodo.24462323
% (CC BY 4.0). The importer follows the hyperfine axis convention of the
% author's scripts.
%
% The CHARMM36 box is adapted from TEMPO_Gly_70A.pdb, provided by
% S. M. Jahn, E. R. Canarie, and S. Stoll (doi:10.1021/acs.jpclett.2c00939.s002).
% The TEMPO radical and massless TIP4P water sites were removed.
% This box alone is licensed for non-commercial use under CC BY-NC 4.0
% (https://creativecommons.org/licenses/by-nc/4.0/).
%
% Only AMBER CP-2 is computed at order eight. The CHARMM and OPLS
% order-eight markers in (b) are omitted; their RMSD tables stop at seven.
% The simulations cover all experimental times at 0.05 microsecond steps;
% the decay panels show 0 to 25 microseconds, not the full RMSD interval.
%
% Calculation time: about 84 minutes on 64 process workers.
%
% talos@spindynamics.org

function lcce_glycerol_orders()

% Solvent boxes and the 41-orientation powder quadrature
folder=fileparts(mfilename('fullpath'));
boxes={'amber','charmm','opls'};
grid=readmatrix(fullfile(folder,'glycerol_powder_grid.csv'));

% Local orders by solvent box (rows) and Carr-Purcell sequence (columns)
pulses=[2 3];
orders={2:8 2:7;...
        2:7 2:7;...
        2:7 2:7};
times=(0:0.05:45)*1e-6;

% Calculate a powder decay for each solvent, order, and pulse count
powder=cell(size(orders));
for b=1:numel(boxes)

    % Include all protons within 20 Angstrom of the solvent box centroid
    [sys,inter]=lcce_solvent(fullfile(folder,['glycerol_' boxes{b} '_box.cc1']),20);
    sys.parallel={'processes',64};
    sys.output='hush';

    % Spinach housekeeping
    spin_system=create(sys,inter);

    % Allocate the order ladders for this solvent
    for n=1:numel(pulses)
        powder{b,n}=zeros(numel(times),numel(orders{b,n}));
    end

    % Compile each nearest-neighbour family once for both pulse trains
    for k=unique([orders{b,:}])

        % Include remote proton pairs out to 6 Angstrom
        spin_system=lcce_compile(spin_system,k,6);
        for n=1:numel(pulses)

            % Select the orders available for this box and pulse count
            column=(orders{b,n}==k);
            if ~any(column), continue; end

            % Compute the complete cluster product for each crystallite
            nloops=pulses(n);
            echoes=zeros(size(grid,1),numel(times));
            parfor j=1:size(grid,1)
                parameters=struct('times',times,'nloops',nloops,'orientation',grid(j,1:3));
                echoes(j,:)=lcce_echo(spin_system,parameters);
            end

            % Powder-average the echoes, not the individual cluster factors
            powder{b,n}(:,column)=echoes.'*grid(:,4);

        end

    end

end

% Compare AMBER decay curves on the left and errors against experiment on the right
kfigure('Position',[100 100 1050 760]);
tiledlayout(2,2,'TileSpacing','compact');
panels=['ab';'cd'];
for n=1:numel(pulses)

    % Read the measured echo and its stretched-exponential fit
    trace=readmatrix(fullfile(folder,sprintf('glycerol_cp%d_jeschke.csv',pulses(n))));

    % Overlay the independently simulated AMBER decays on the measurement
    nexttile(); hold on;
    plot(trace(:,1),trace(:,2),'k.','MarkerSize',3);
    plot(trace(:,1),trace(:,3),'-','Color',[0.5 0.5 0.5],'LineWidth',2);
    plot(1e6*times,powder{1,n},'LineWidth',1.2);
    xlim([0 25]);
    kxlabel('Total echo time / $\mu$s'); kylabel('Normalised echo amplitude');
    ktitle(sprintf('(%c) CP-%d: AMBER',panels(n,1),pulses(n)));
    if n==1
        klegend(["Experiment" "SE fit" "LCCE-"+orders{1,n}],'Location','northeast');
    end

    % Evaluate RMSD on every experimental sample, including those beyond 25 microseconds
    nexttile(); hold on;
    for b=1:numel(boxes)
        sampled=interp1(1e6*times,powder{b,n},trace(:,1),'spline');
        plot(orders{b,n},rms(sampled-trace(:,2),1),'.','MarkerSize',16);
    end

    % Compare the simulation errors with the stretched-exponential fit residual
    yline(rms(trace(:,3)-trace(:,2)),'k:','LineWidth',1.5);
    xticks(unique([orders{:,n}]));
    kxlabel('LCCE order'); kylabel('RMSD to experiment');
    ktitle(sprintf('(%c) CP-%d: convergence',panels(n,2),pulses(n)));
    if n==1
        klegend('AMBER','CHARMM','OPLS','SE fit','Location','northeast');
    end

end

end

% #NHEAD #NWIKI

