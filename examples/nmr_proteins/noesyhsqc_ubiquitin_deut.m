% 1H-15N-1H NOESY-HSQC spectrum of 15N-labelled ubiquitin at 900
% MHz with 90 ms mixing time. It is assumed that the protein is
% not 13C-labelled. Sites without shift assignments are
% omitted. Retained protons matching the deuteration list are
% replaced by explicit spin-1 deuterons.
%
% Calculation time: a week on 32 cores, needs 512 GB of RAM.
%
% ledwards@cbs.mpg.de
% ilya.kuprov@weizmann.ac.il
% andras_boeszoermenyi@hms.harvard.edu

function noesyhsqc_ubiquitin_deut()

% Protein data import
protein_dir=fullfile(fileparts(mfilename('fullpath')),...
                     '..','standard_systems','proteins');
options.pdb_mol=1;
options.select='all';
options.noshift='delete';
options.csa_file=fullfile(protein_dir,'1d3z.csa');
options.deuterate={'HA','HB','HB1','HB2','HB3','HG','HG1','HG2','HG3',...
                   'HD','HD1','HD2','HD3','HE','HE1','HE2','HE3','HZ',...
                   'HZ1','HZ2','HZ3','HH','HH1','HH2','HH3'};
[sys,inter]=protein(fullfile(protein_dir,'1d3z.pdb'),...
                    fullfile(protein_dir,'1d3z.bmrb'),options);

% Magnet field
sys.magnet=21.1356;

% Tolerances
sys.tols.inter_cutoff=2.0;
sys.tols.prox_cutoff=4.0;

% Relaxation theory
inter.relaxation={'redfield','t1_t2'};
inter.r1_rates=num2cell(100*strcmp('2H',sys.isotopes));
inter.r2_rates=num2cell(100*strcmp('2H',sys.isotopes));
inter.rlx_keep='kite';
inter.equilibrium='zero';
inter.tau_c={1e-8};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'IK-1'};
bas.connectivity={'scalar_couplings'};
bas.inter_level={4}; bas.prox_level={3};

% Algorithmic options
sys.enable={'zte','prop_cache','greedy'};
sys.disable={'asyredf'};

% Create the spin system structure
spin_system=create(sys,inter);

% Kill carbons
spin_system=kill_spin(spin_system,strcmp('13C',spin_system.comp.isotopes));

% Build the basis
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.tmix=0.090;
parameters.J=90.0;
parameters.npoints=[128 64 128];
parameters.zerofill=[512 256 512];
parameters.spins={'1H','15N','1H'};
parameters.offset=[4250 -10600 4250];
parameters.sweep=[10750 3000 10750];
parameters.axis_units='ppm';

% Simulation
fid=liquid(spin_system,@noesyhsqc,parameters,'nmr');

% Apodisation
fid.pos_pos=apodisation(spin_system,fid.pos_pos,{{'sqcos'},{'sqcos'},{'sqcos'}});
fid.pos_neg=apodisation(spin_system,fid.pos_neg,{{'sqcos'},{'sqcos'},{'sqcos'}});
fid.neg_pos=apodisation(spin_system,fid.neg_pos,{{'sqcos'},{'sqcos'},{'sqcos'}});
fid.neg_neg=apodisation(spin_system,fid.neg_neg,{{'sqcos'},{'sqcos'},{'sqcos'}});

% F3 Fourier transform
f3_pos_pos=fftshift(fft(fid.pos_pos,parameters.zerofill(3),3),3);
f3_pos_neg=fftshift(fft(fid.pos_neg,parameters.zerofill(3),3),3);
f3_neg_pos=fftshift(fft(fid.neg_pos,parameters.zerofill(3),3),3);
f3_neg_neg=fftshift(fft(fid.neg_neg,parameters.zerofill(3),3),3);

% Absorption part of F3 signal
f3_pos=f3_pos_pos+conj(f3_neg_neg);
f3_neg=f3_neg_pos+conj(f3_pos_neg);

% F2 Fourier transform 
f3f2_pos=fftshift(fft(f3_pos,parameters.zerofill(2),2),2);
f3f2_neg=fftshift(fft(f3_neg,parameters.zerofill(2),2),2);

% Absorption part of F2 signal
f3f2=f3f2_pos+conj(f3f2_neg);

% F1 Fourier transform
spectrum=fftshift(fft(f3f2,parameters.zerofill(1),1),1);

% Plotting
kfigure(); plot_3d(spin_system,-real(spectrum),parameters,...
                   10,[0.01 0.1 0.01 0.1],2,'positive');

end

