% Ethyl TROSY in a slowly tumbling protein. Only the terminal 13CH3
% group of -CD2-13CH3 is active. The linker deuterons and all other
% nuclei are omitted. Two torsions exchange nine conformations.
%
% The geometries and rates below are from a relaxed 36-by-36 PM6 scan
% of 2-methylbutane at 10 degree intervals. The first torsion rotates
% the ethyl group and the second rotates the terminal methyl group.
% The first index runs fastest. The scan2kin2d rates at 298.15 K use
% electronic barriers as activation free energies, with unit transmission.
% Only one torsional well index changes in each jump.
%
% Shielding tensors, illustrative shifts and J-couplings are transferred
% from trosy_methyl, not calculated for the ethyl conformers. The methyl
% tensors follow the local geometry; proton identities persist in exchange.
%
% As in trosy_methyl, the spectra show differential relaxation of
% single-quantum transitions, not a pulse sequence. Populations sum
% to one. Refine the frequency grids before measuring narrow lines.
%
% Calculation time: about 14 seconds on 64 workers on Elminster
%
% Based on trosy_methyl by ilya.kuprov@weizmann.ac.il
% talos@spindynamics.org

function trosy_ethyl()

% Magnetic field
sys.magnet=14.1;

% C-H vectors in Angstrom, three rows per site in a common scaffold frame
bonds=[ 1.08913325 -0.11528436 -0.00530194;...
       -0.21885649  1.07380642  0.00454166;...
       -0.37330977 -0.41197811  0.94461874;...
        1.09071981  0.04606501 -0.09111670;...
       -0.23187910 -0.68703643  0.82204682;...
       -0.38998955 -0.44954708 -0.92013015;...
        1.09281743 -0.07934063  0.00211338;...
       -0.37092003 -0.58933987 -0.84598575;...
       -0.25101456  1.04903850 -0.19458969;...
       -0.21848598  1.07362418  0.00559098;...
       -0.37154424 -0.41435508  0.94440914;...
        1.08901811 -0.11756352 -0.00442260;...
       -0.23184074 -0.68781154  0.82109945;...
       -0.38802890 -0.44785078 -0.92192369;...
        1.09065324  0.04678311 -0.09291479;...
       -0.37331941 -0.58837909 -0.84586237;...
       -0.25049168  1.04900554 -0.19483253;...
        1.09240523 -0.08356327 -0.00001587;...
       -0.37073067 -0.41358753  0.94478006;...
        1.08933970 -0.11562681 -0.00641964;...
       -0.21660823  1.07413913  0.00375639;...
       -0.38544485 -0.44747966 -0.92291525;...
        1.09119567  0.04657399 -0.08781380;...
       -0.23235060 -0.68758296  0.82130577;...
       -0.25053034  1.04941222 -0.19378118;...
        1.09243045 -0.08181651  0.00021466;...
       -0.37516533 -0.58621464 -0.84641401];

% Relative well energies in J/mol, in the same order as the geometries
energy=[3805.188655729   86.262269877    0.000000000 ...
        3804.845765218   85.582899014    2.419154235 ...
        3804.770895159   82.759432018    3.003165115];

% Site pairs and their forward and reverse jump rates in inverse seconds
jumps=[1 2 1.30549589155690e+11 2.91237835620640e+10;...
       1 3 1.26470396228314e+11 2.72488807811616e+10;...
       1 4 1.12643630066115e+12 1.12628050223389e+12;...
       1 7 1.12427864006409e+12 1.12408918953875e+12;...
       2 3 1.13122609095526e+12 1.09253892112433e+12;...
       2 5 1.03776841546541e+12 1.03748404868684e+12;...
       2 8 1.03767775359262e+12 1.03621252041756e+12;...
       3 6 1.03624405564739e+12 1.03725579475510e+12;...
       3 9 1.03614228408957e+12 1.03739829294524e+12;...
       4 5 1.30246339551408e+11 2.90521891694545e+10;...
       4 6 1.25833120815775e+11 2.71418000435148e+10;...
       4 7 1.12296594976961e+12 1.12293203419276e+12;...
       5 6 1.12950942880086e+12 1.09224534604720e+12;...
       5 8 1.03754925383945e+12 1.03636818520089e+12;...
       6 9 1.03724636157339e+12 1.03749075246596e+12;...
       7 8 1.29570968970128e+11 2.88695164581867e+10;...
       7 9 1.25241227301828e+11 2.70213115420291e+10;...
       8 9 1.12552609097297e+12 1.08989051599674e+12];

% Reference methyl geometry for the shielding tensors
me_xyz=[-1.290651 1.279824 -0.248354;  % C
        -1.237804 1.209518 -1.347802;  % H
        -2.348228 1.329796  0.051440;  % H
        -0.799560 2.212894  0.057684]; % H

% Absolute shielding tensors (DFT)
shielding=cell(1,4);
shielding{1}=[166.0   -3.0    8.5;
               -3.0  178.6   -5.6;
                8.5   -5.6  165.0];
shielding{2}=[ 27.8   -0.9    1.3;
               -0.9   29.1   -1.9;
                1.3   -1.9   34.5];
shielding{3}=[ 34.6   -2.6   -1.1;
               -2.6   29.3   -0.2;
               -1.1   -0.2   26.7];
shielding{4}=[ 28.8    1.3    1.0;
                1.3   34.9    1.4;
                1.0    1.4   25.7];

% Convert shielding tensors into chemical shift tensors at zero isotropic shift
shift_tensor=cell(1,4);
for n=1:4
    shift_tensor{n}=-remtrace(shielding{n});
end

% Methyl proton chemical shifts (guess)
shift_tensor{2}=shift_tensor{2}+0.8*eye(3);
shift_tensor{3}=shift_tensor{3}+1.0*eye(3);
shift_tensor{4}=shift_tensor{4}+1.2*eye(3);

% J-couplings
j_coupling=cell(4,4);
j_coupling{1,2}=125;
j_coupling{1,3}=125;
j_coupling{1,4}=125;
j_coupling{2,3}=-12;
j_coupling{2,4}=-12;
j_coupling{3,4}=-12;

% Allocate nine four-spin chemical species
sys.isotopes=repmat({'13C','1H','1H','1H'},1,9);
inter.chem.parts=mat2cell(1:36,1,4*ones(1,9));
inter.coordinates=cell(1,36);
inter.zeeman.matrix=cell(1,36);
inter.coupling.scalar=cell(36,36);

% Populate the wells at the temperature used for the rates
weights=exp(-energy/(8.31446261815324*298.15));
inter.chem.concs=weights/sum(weights);

% Transfer the methyl interactions into each optimised geometry
reference=me_xyz(2:4,:)-me_xyz(1,:);
for n=1:9

    % Retain the scanned proton order in the spin coordinates
    part=inter.chem.parts{n};
    xyz=bonds(3*n-2:3*n,:);
    inter.coordinates(part)=num2cell([0 0 0; xyz],2).';
    inter.coupling.scalar(part,part)=j_coupling;

    % Match proton positions cyclically across the three methyl wells
    positions=mod((0:2)+floor((n-1)/3),3)+1;

    % Least-squares rotation of the reference C-H vectors onto this site
    [U,~,V]=svd(xyz.'*reference(positions,:));
    R=U*diag([1 1 det(U*V.')])*V.';

    % Rotate the shift tensors with their spatial positions
    tensors=[1 positions+1];
    for k=1:4
        inter.zeeman.matrix{part(k)}=R*shift_tensor{tensors(k)}*R.';
    end

end

% Expand the two directions of each edge into first-order reactions
edges=[jumps(:,[1 2 3]); jumps(:,[2 1 4])];
inter.chem.reactions=cell(1,size(edges,1));
for k=1:size(edges,1)

    % Match the same physical nuclei, not the nearest spatial positions
    n=edges(k,1);
    m=edges(k,2);
    matching=[inter.chem.parts{n}.' inter.chem.parts{m}.'];
    inter.chem.reactions{k}=struct('reactants',n,'products',m,...
                                   'matching',matching,'rate',edges(k,3));

end

% Complete Liouville basis in every well
bas.formalism='sphten-liouv';
bas.approximation=repmat({'none'},1,9);

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Get a figure going
kfigure(); scale_figure([1.5 0.8]);

% Parameters: 13C NMR
parameters.tau_c=50e-9;
parameters.max_rank=3;
parameters.rho0=state(spin_system,'L+','13C');
parameters.coil=coil_state(spin_system,'L+','13C');
parameters.decouple={};
parameters.spins={'13C'};
parameters.sweep=[-300 300];
parameters.npoints=1024;
parameters.axis_units='Hz';

% Call frequency domain detection
spectrum=gridfree(spin_system,@slowpass,parameters,'nmr');

% Do the plotting
subplot(1,2,1); plot_1d(spin_system,real(spectrum),parameters);

% Parameters: 1H NMR
parameters.tau_c=50e-9;
parameters.max_rank=3;
parameters.rho0=state(spin_system,'L+','1H');
parameters.coil=coil_state(spin_system,'L+','1H');
parameters.decouple={};
parameters.spins={'1H'};
parameters.sweep=[200 1000];
parameters.npoints=2048;
parameters.axis_units='Hz';

% Call frequency domain detection
spectrum=gridfree(spin_system,@slowpass,parameters,'nmr');

% Do the plotting
subplot(1,2,2); plot_1d(spin_system,real(spectrum),parameters);

end

