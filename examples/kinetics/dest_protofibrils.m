% Exchange of soluble amyloid-beta 40 with its protofibrils, Fawzi et al.,
% https://doi.org/10.1038/nature10577, Fig. 1a-d. The dilute Glu3 control
% shows direct saturation. In the concentrated sample, saturation reaches
% the monomer through two bound environments: tethered and in contact.
% Lines reconstruct the solid profiles; circles are the published points.
% Residue-specific contact/tether ratios and tethered R2 are read from
% Fig. 3; free-spin rates and offsets come from the authors' DESTfit data.
%
% Calculation time: about a minute on one local worker.
%
% talos@spindynamics.org

function dest_protofibrils()

% Proton frequency of the spectrometer and nitrogen irradiation channel
sys.magnet=2*pi*900e6/spin('1H');
sys.parallel={'processes',1};
parameters.spins={'15N'};
parameters.pulse_dur=0.9;

% Glu3 dilute control, followed by Glu3, Leu17, and Asn27 at 270 micromolar
labels={'Glu3, 50 $\mu$M','Glu3, 270 $\mu$M',...
        'Leu17, 270 $\mu$M','Asn27, 270 $\mu$M'};
centre=[178.727 178.727 499.873 180.793];    % Hz above 118.5 ppm
r1_free=[1.31832 1.31832 1.66583 1.53264];  % inverse seconds
r2_free=[3.79 3.79 6.21 10.47];             % inverse seconds
r2_tether=[24.15 190.64 95.87];             % inverse seconds
contact_ratio=[0.08837 0.42981 0.16342];    % contact / tethered

% Read the normalised intensities digitised from Fig. 1a-d
points=readtable('dest_ab40_points.csv');
offsets=-36000:200:36000;
colours=[0.90 0.40 0.05; 0.13 0.38 0.70];

% Construct one physical model per panel
kfigure(); scale_figure([1.55 1.40]);
for k=1:4

    % No bound component is required for the dilute control
    if k==1

        % Free monomer
        sys.isotopes={'15N'};
        inter.chem.parts={1};
        inter.chem.concs=1;
        inter.chem.reactions={};
        inter.r1_rates={r1_free(k)};
        inter.r2_rates={r2_free(k)};
        powers=170;

    else

        % Split association according to each residue's contact/tether ratio
        on_rate=3;
        off_rate=51;
        to_tether=on_rate/(1+contact_ratio(k-1));
        to_contact=on_rate-to_tether;

        % Free monomer exchanges with each bound state
        sys.isotopes={'15N','15N','15N'};
        inter.chem.parts={1,2,3};
        inter.chem.concs=[off_rate to_tether to_contact]/(on_rate+off_rate);
        inter.chem.reactions={struct('reactants',1,'products',2,'matching',[1 2],'rate',to_tether),...
                              struct('reactants',2,'products',1,'matching',[2 1],'rate',off_rate),...
                              struct('reactants',1,'products',3,'matching',[1 3],'rate',to_contact),...
                              struct('reactants',3,'products',1,'matching',[3 1],'rate',off_rate)};

        % Tethering retains mobility; direct contact greatly accelerates R2
        inter.r1_rates={r1_free(k),r1_free(k),0.5};
        inter.r2_rates={r2_free(k),r2_tether(k-1),18800};
        powers=[170 350];

    end

    % All states share the residue's shift relative to the nitrogen carrier
    shift=-hz2ppm(centre(k),sys.magnet,'15N');
    inter.zeeman.scalar=repmat({shift},size(sys.isotopes));
    inter.relaxation={'t1_t2'};
    inter.equilibrium='zero';
    inter.rlx_keep='secular';

    % Complete one-spin Liouville spaces
    bas.formalism='sphten-liouv';
    bas.approximation=repmat({'none'},size(inter.chem.parts));

    % Spinach housekeeping
    spin_system=create(sys,inter);
    spin_system=basis(spin_system,bas);

    % Only free monomer longitudinal order survives preparation and readout
    parameters.rho0=state(spin_system,'Lz',1);
    parameters.coil=coil_state(spin_system,'Lz',1);

    % Duration-matched RF-off reference
    parameters.sat_frq=0;
    parameters.irr_powers=0;
    reference=liquid(spin_system,@sat_transfer,parameters,'nmr');

    % Negative nitrogen gamma reverses the sign of the transmitter offsets
    parameters.sat_frq=-offsets;
    parameters.irr_powers=powers;
    signal=liquid(spin_system,@sat_transfer,parameters,'nmr');

    % Overlay the calculated profiles and experimental points
    subplot(2,2,k); hold on;
    for n=1:numel(powers)

        % Compare at the original carrier without recentring individual peaks
        use=(points.panel==k)&(points.rf_hz==powers(n));
        plot(offsets/1e3,real(signal(:,n)/reference),'Color',colours(n,:),...
             'DisplayName',sprintf('%g Hz',powers(n)));
        plot(points.offset_hz(use)/1e3,points.intensity(use),'o',...
             'Color',colours(n,:),'MarkerSize',4,'HandleVisibility','off');

    end

    % Frequency decreases from left to right in the published figure
    set(gca,'XDir','reverse'); axis([-36 36 0 1.08]);
    kxlabel('$^{15}$N offset from carrier, kHz'); kylabel('$I/I_{\rm off}$');
    ktitle(labels{k}); klegend('Location','southwest');

end

end


