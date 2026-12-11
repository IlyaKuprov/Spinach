% Effect of one to five Carr-Purcell pi pulses on electron decoherence
% in water/glycerol glass: Fig. 4 of G. Jeschke, Quantitative Simulation
% of Dynamical Decoupling by Local Cluster Correlation Expansion,
% doi:10.21203/rs.3.rs-11846201/v1. The AMBER and OPLS boxes, measured
% echoes, and reference values are from J. Soetbeer and G. Jeschke,
% doi:10.5281/zenodo.24462323 (CC BY 4.0). The 41-node powder grid
% follows the quadrature specified in the archived scripts. The importer
% follows the hyperfine axis convention of the author's scripts.
%
% The CHARMM36 box is adapted from TEMPO_Gly_70A.pdb, provided by
% S. M. Jahn, E. R. Canarie, and S. Stoll (doi:10.1021/acs.jpclett.2c00939.s002).
% The TEMPO radical and massless TIP4P water sites were removed.
% This box alone is licensed for non-commercial use under CC BY-NC 4.0
% (https://creativecommons.org/licenses/by-nc/4.0/).
%
% All three solvent boxes are simulated at LCCE-7. For CP-2 decay time
% only, the archived AMBER area indicates LCCE-8; the same order is
% inferred for CHARMM and OPLS. The finite integration grids are
% reconstructions. Experimental decay times are quoted, not obtained by
% integrating the SE fit. Experimental RMSD is the deviation of that fit
% from the measured echo. Ortho-terphenyl (OTP) is shown as published:
% the solvent coordinates were not deposited.
%
% Calculation time: about three and a quarter hours on 64 process workers.
%
% talos@spindynamics.org

function lcce_glycerol_pulses()

% Solvent boxes, powder orientations, and published Fig. 4 data
folder=fileparts(mfilename('fullpath'));
boxes={'glycerol_amber_box.cc1','glycerol_charmm_box.cc1','glycerol_opls_box.cc1'};
grid=readmatrix(fullfile(folder,'glycerol_powder_grid.csv'));
pub_tdec=readmatrix(fullfile(folder,'glycerol_pulses_tdec.csv'));
pub_rmsd=readmatrix(fullfile(folder,'glycerol_pulses_rmsd.csv'));

% Pulse counts, local orders, and experimental comparison
pulses=1:5;
orders=[7 8];
tdec=zeros(numel(pulses),numel(boxes));
rmsd=zeros(numel(pulses),numel(boxes));
measured=cell(numel(pulses),1);
fit_rmsd=zeros(numel(pulses),1);
for n=pulses

    % Keep the acquisition times and compare the stretched exponential with the data
    trace=readmatrix(fullfile(folder,sprintf('glycerol_cp%d_jeschke.csv',n)));
    measured{n}=trace(:,1:2);
    fit_rmsd(n)=sqrt(mean((trace(:,3)-trace(:,2)).^2));

end

% Build each solvent proton bath once
for b=1:numel(boxes)

    % Centre the electron in the box and retain protons within 20 Angstrom
    [sys,inter]=lcce_solvent(fullfile(folder,boxes{b}),20);
    sys.parallel={'processes',64};
    sys.output='hush';
    spin_system=create(sys,inter);

    % Compile each local order once, adding missing pairs within 6 Angstrom
    for k=1:numel(orders)

        % Only the CP-2 decay time requires the higher order
        spin_system=lcce_compile(spin_system,orders(k),6);
        if k==1
            sequences=pulses;
        else
            sequences=2;
        end

        % Sample total echo times in microseconds, covering every acquisition time
        for n=sequences

            % Use the reconstructed spacing and include both integration endpoints
            if n==1
                times=linspace(0,40,768);
            elseif k==2
                times=linspace(0,40,2048);
            else
                times=0:0.1:80;
            end

            % Powder-average complete local echoes, not individual cluster factors
            echo=zeros(size(times));
            parfor j=1:size(grid,1)

                % The propagator takes total times in seconds and Euler angles in radians
                node=grid(j,:);
                parameters=struct('orientation',node(1:3),'times',1e-6*times,'nloops',n);
                echo=echo+node(4)*lcce_echo(spin_system,parameters);

            end

            % Compare the seventh-order echo with every measured time point
            if k==1
                trace=measured{n};
                predicted=interp1(times,echo,trace(:,1),'pchip');
                rmsd(n,b)=sqrt(mean((predicted-trace(:,2)).^2));
            end

            % Integrate the normalised simulated echo without fitting a decay function
            if (n~=2)||(k==2)
                tdec(n,b)=(times(2)-times(1))*sum(echo)/echo(1);
            end

        end

    end

end

% Decay time versus number of refocusing pulses
kfigure('Position',[100 100 1060 460]);
tiledlayout(1,2,'TileSpacing','compact');
nexttile();
plot(pulses,pub_tdec(:,2),'d',pulses,pub_tdec(:,3),'x',...
     pulses,pub_tdec(:,4),'o',pulses,tdec(:,1),'s',...
     pulses,tdec(:,2),'^',pulses,tdec(:,3),'+','LineWidth',1.4);
xticks(pulses); xlim([0.8 5.2]);
kxlabel('Number of $\pi$ pulses'); kylabel('$T_{\rm dec}$ / $\mu$s');
ktitle('(a) Decay time'); kgrid();

% RMSD of the calculated or fitted echo on the experimental grid
nexttile();
plot(pulses,pub_rmsd(:,2),'d',pulses,pub_rmsd(:,3),'x',...
     pulses,fit_rmsd,'o',pulses,rmsd(:,1),'s',...
     pulses,rmsd(:,2),'^',pulses,rmsd(:,3),'+','LineWidth',1.4);
xticks(pulses); xlim([0.8 5.2]);
kxlabel('Number of $\pi$ pulses'); kylabel('RMSD of normalised echo');
ktitle('(b) Fit quality'); kgrid();

% Identify which solvent simulations are calculated here
labels=klegend('OTP exp. (published)','OTP simulation (published)',...
               'Water/glycerol exp.','AMBER (Spinach)',...
               'CHARMM (Spinach)','OPLS (Spinach)','NumColumns',3);
labels.Layout.Tile='south';

end

% #NHEAD #NWIKI

