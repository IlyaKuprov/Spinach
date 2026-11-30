% Four-state carbon-13 CEST of N6-methyladenosine in RNA: Fig. 5b of
% Liu et al., https://doi.org/10.1038/s41467-021-25253-8. Two reporters
% see the same exchange between duplex and single strands, each with
% syn and anti methylamino conformers. Their different chemical shifts
% and relaxation rates give markedly different saturation profiles.
%
% Symbols are measured intensities. Lines use the authors' constrained
% kinetic model, not a new fit. Parameters and data are from Table S2
% and https://doi.org/10.5281/zenodo.5106694. At 65 C the C8 archive
% lists 20 and 40 Hz; the printed legend reads 10 and 20 Hz. The RF
% amplitudes in this example follow the archived acquisitions.
%
% Calculation time: about a minute on one local worker.
%
% talos@spindynamics.org

function cest_methyladenosine()

% Field from the measured carbon Larmor frequency
sys.magnet=2*pi*150.784627e6/spin('13C');
sys.isotopes={'13C','13C','13C','13C'};
sys.parallel={'processes',1};

% States: duplex anti, duplex syn, single-strand syn, single-strand anti
inter.chem.parts={1,2,3,4};
edges=[1 2; 2 3; 3 4; 4 1];
temperatures=[55 65];
minor_pops=[0.01193 0.04489 0.00200;...
            0.01000 0.22155 0.01990];

% Apparent first-order rate sums at the sample concentrations, inverse seconds
exchange=[ 517.91790 115.00000  6400.00000  569.00000;...
          1090.00000 509.99963 21904.52512 1140.48397];

% Reporter parameters in panel order: C2 at 55/65 C, then C8 at 55/65 C
shifts=[0 2.43551 1.55464 0.70000;...
        0 2.20000 1.69000 1.08000;...
        0 0.00000 2.17571 0.00000;...
        0 0.00000 2.40000 0.00000];
r1=[4.71 3.44 4.49 3.47];
r2=[10.68 10.68  38.36662  45.50;...
     6.93  6.93  17.10000  17.10;...
    12.71 12.71 132.00000 138.00;...
     5.20  5.20  87.90000  82.01];

% Phase cycling cancels recovery of unlabelled equilibrium magnetisation
inter.relaxation={'t1_t2'};
inter.equilibrium='zero';
inter.rlx_keep='secular';
bas.formalism='sphten-liouv';
bas.approximation={'none','none','none','none'};

% Gaussian RF amplitude distribution used in the published calculation
nodes=linspace(-2,2,20);
weights=exp(-nodes.^2/2);
weights=weights/sum(weights);
parameters.pulse_dur=0.2;
parameters.spins={'13C'};

% Measured intensities, normalised against zero-duration references
points=readtable('cest_m6a_points.csv');
sites=[2 8];
colours=[0.10 0.10 0.10; 0.83 0.13 0.13; 0.12 0.30 0.76;...
         0.12 0.55 0.22; 0.00 0.65 0.72; 0.72 0.20 0.60];

% Compile detailed-balance reaction records at each temperature
kfigure(); scale_figure([1.60 1.45]);
for t=1:2

    % Populations turn each pairwise exchange rate into two directed rates
    pops=[1-sum(minor_pops(t,:)) minor_pops(t,:)];
    inter.chem.concs=pops;
    inter.chem.reactions=cell(1,2*size(edges,1));
    for e=1:size(edges,1)

        % Each reaction transfers the same labelled carbon into a new environment
        pair=edges(e,:);
        rates=exchange(t,e)*pops(fliplr(pair))/sum(pops(pair));
        inter.chem.reactions{2*e-1}=struct('reactants',pair(1),'products',pair(2),...
                                          'matching',pair,'rate',rates(1));
        inter.chem.reactions{2*e}=struct('reactants',pair(2),'products',pair(1),...
                                        'matching',fliplr(pair),'rate',rates(2));

    end

    % Reporters share the exchange graph but have different spin interactions
    for s=1:2

        % Relative chemical shifts (ppm) and relaxation rates (inverse seconds)
        panel=2*(s-1)+t;
        inter.zeeman.scalar=num2cell(shifts(panel,:));
        inter.r1_rates=repmat({r1(panel)},1,4);
        inter.r2_rates=num2cell(r2(panel,:));

        % Spinach housekeeping
        spin_system=create(sys,inter);
        spin_system=basis(spin_system,bas);

        % Select duplex anti longitudinal order for preparation and readout
        parameters.rho0=state(spin_system,'Lz',1);
        parameters.coil=coil_state(spin_system,'Lz',1);
        reference=parameters.coil'*parameters.rho0;

        % Include every experimental offset in the plot grid
        obs=points((points.temp_c==temperatures(t))&(points.carbon==sites(s)),:);
        parameters.sat_frq=unique([linspace(-1000,1000,401)'; obs.offset_hz]);
        freq_axis=hz2ppm(parameters.sat_frq,spin_system.inter.magnet,'13C');
        powers=unique(obs.rf_hz);

        % Compare one calculated line with the measurements at each RF power
        subplot(2,2,panel); hold on;
        for n=1:numel(powers)

            % Average complete irradiation experiments over the RF distribution
            parameters.irr_powers=powers(n)*(1+0.045*nodes);
            signals=liquid(spin_system,@sat_transfer,parameters,'nmr');
            profile=real(signals*weights'/reference);

            % Plot the measured data and the reconstruction in the same units
            use=(obs.rf_hz==powers(n));
            obs_axis=hz2ppm(obs.offset_hz(use),spin_system.inter.magnet,'13C');
            plot(freq_axis,profile,'Color',colours(n,:),...
                 'DisplayName',sprintf('%.0f Hz',powers(n)));
            errorbar(obs_axis,obs.intensity(use),obs.sigma(use),'.',...
                     'Color',colours(n,:),'CapSize',0,'HandleVisibility','off');

        end

        % Match the offset and intensity axes across the four panels
        axis([-7 7 -0.1 0.6]); kxlabel('RF offset from duplex anti, ppm');
        kylabel('$I/I_0$'); ktitle(sprintf('C%d, %d $^\\circ$C',sites(s),temperatures(t)));
        klegend('Location','southwest','NumColumns',ceil(numel(powers)/2),'FontSize',8);

    end

end

end


