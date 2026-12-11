% Distance dependence of the Carr-Purcell echo decay in water/glycerol
% glass, Fig. 5 of G. Jeschke, Quantitative Simulation of Dynamical
% Decoupling by Local Cluster Correlation Expansion,
% doi:10.21203/rs.3.rs-11846201/v1. The AMBER box, quadrature
% specification, and decay data are from doi:10.5281/zenodo.24462323.
% The importer follows the hyperfine axis convention of the author's scripts.
%
% The inner shells identify the AMBER box and support LCCE-7. Panel
% (a) samples the experimental integral decay times; panel (b) samples
% the simulated LCCE-7 ten-percent crossings. The sample times are
% inferred from the archived radial profiles: a spacing of 0.1 us is
% consistent with CP-2 to CP-5. The two Hahn samples are also inferred;
% the original sampling grid was not deposited.
% Overlap corrections and extra pairs affect the total echo but are
% not assigned to individual protons in this distance analysis.
%
% Calculation time: about one minute on 64 process workers.
%
% talos@spindynamics.org

function lcce_glycerol_radial()

% Water/glycerol 1:1 v/v at 50 K, and the 41-node powder quadrature
folder=fileparts(mfilename('fullpath'));
[sys,inter]=lcce_solvent(fullfile(folder,'glycerol_amber_box.cc1'),20);
grid=readmatrix(fullfile(folder,'glycerol_powder_grid.csv'));
angles=grid(:,1:3);
weights=grid(:,4);
sys.parallel={'processes',64};
sys.output='hush';

% Spinach housekeeping: seven-proton neighbourhoods and a 6 Angstrom pair cutoff
order=7;
spin_system=create(sys,inter);
spin_system=lcce_compile(spin_system,order,6);

% Bin each generating proton by its distance from the central electron
centres=0.25:0.5:19.75;
xyz=vertcat(spin_system.inter.coordinates{2:end});
[~,bins]=min(abs(vecnorm(xyz,2,2)-centres),[],2);

% Total echo times in microseconds: experimental Tdec and simulated T10%
times=[ 4.3807  6.4668;...
       11.2    14.8;...
       14.8    22.6;...
       19.8    28.1;...
       25.1    36.4];

% Powder-average complete bin products, not proton echoes or their logarithms
powder=zeros(numel(centres),2,5);
parfor k=1:numel(weights)

    % Each crystallite contributes a shell profile for each sequence and time
    echo_times=1e-6*times;
    shells=ones(numel(centres),2,5);
    for n=1:5

        % Raw nearest-cluster echoes, with unit rows for duplicate neighbourhoods
        parameters=struct('orientation',angles(k,:),'times',echo_times(n,:),'nloops',n);
        [~,local]=lcce_echo(spin_system,parameters);

        % Multiply only within shells at this field orientation
        for j=1:numel(centres)
            shells(j,:,n)=prod(local(bins==j,:),1);
        end

    end

    % Add this orientation's complete shell products to the powder average
    powder=powder+weights(k)*shells;

end

% Normalise to the summed log attenuation of the raw shell products
cumulative=cumsum(log(powder./sum(weights)),1);
profiles=cumulative./cumulative(end,:,:);

% Compare the sensitive distance ranges at the two characteristic times
kfigure('Position',[100 100 1020 420]);
tiledlayout(1,2,'TileSpacing','compact');
panels={'(a) $T_{\rm dec}$','(b) $T_{10\%}$'};
for k=1:2

    % Each curve is the cumulative fraction for one Carr-Purcell sequence
    nexttile(); plot(centres,squeeze(profiles(:,k,:)),'LineWidth',1.5);
    xlim([0 20]); ylim([0 1]);
    kxlabel('Electron--proton distance / $\mathrm{\AA}$');
    kylabel('Cumulative decay contribution');
    ktitle(panels{k}); kgrid();
    if k==1
        klegend("CP-"+(1:5),'Location','southeast');
    end

end

end

% #NHEAD #NWIKI

