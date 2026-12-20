% Powder-averaged steady-state DNP on a 15N-labelled urea
% molecule at a fixed orientation and distance relative to
% one electron. The plotted frequencies are microwave offsets
% from the free-electron resonance, in MHz.
%
% The electron is in a rotating frame and the nuclei are in
% the laboratory frame. The state space is restricted to
% four-spin orders. The Weizmann DNP relaxation superoperator
% accounts for T1, T2, and dipolar relaxation.
%
% Calculation time: hours
%
% ilya.kuprov@weizmann.ac.il
% alexander.karabanov@nottingham.ac.uk
% walter.kockenberger@nottingham.ac.uk
% yonatan.hovav@weizmann.ac.il
% shimon.vega@weizmann.ac.il

function solid_effect_freq_scan_2()

% Magnetic field
sys.magnet=3.4;

% Spin system
sys.isotopes={'E','15N','1H','1H','15N','1H','1H'};
inter.coordinates={[ 0.00000000    0.00000000   10.14358975];
                   [-0.07640311    1.16112702   -0.61556225];
                   [ 0.08533754    1.99241453   -0.06489225];
                   [ 0.38824423    1.16155815   -1.51333625];
                   [ 0.07640311   -1.16112702   -0.61556225];
                   [-0.08533754   -1.99241453   -0.06489225];
                   [-0.38824423   -1.16155815   -1.51333625]};

% Basis set
bas.formalism='sphten-liouv';
bas.approximation={'IK-0'};
bas.inter_level={4};
bas.projections={[-2 -1 0 +1 +2]};

% Relaxation theory
inter.relaxation={'weizmann'};
inter.rlx_keep='secular';
inter.equilibrium='zero';
inter.weiz_r1e=1e2;
inter.weiz_r1n=0.1;
inter.weiz_r2e=1e5;
inter.weiz_r2n=1e3;
inter.weiz_r1d=1e-3*ones(7,7);
inter.weiz_r2d=1e-3*ones(7,7);
inter.temperature=4.2;

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Sequence parameters
parameters.spins={'E'};
parameters.mw_pwr=2*pi*100e3;
parameters.mw_frq=2*pi*[linspace(144.0,145.5,100)...
                        linspace(14.0,15.5,100)]*1e6;
parameters.coil=[coil_state(spin_system,'Lz','1H')...
                 coil_state(spin_system,'Lz','15N')];
parameters.mw_oper=operator(spin_system,'Lx','E');
parameters.ez_oper=operator(spin_system,'Lz','E');
parameters.grid='rep_2ang_100pts_sph';
parameters.method='lvn-backs';
parameters.needs={'aniso_eq'};
parameters.g_ref=spin_system.tols.freeg;

% Steady state simulation
answer=powder(spin_system,@dnp_freq_scan,parameters,'esr');

% Plotting
kfigure(); scale_figure([1.75 1.75]);
subplot(2,2,1); plot(linspace(144.0,145.5,100),real(answer(1:100,1))); 
kxlabel('Microwave frequency offset from free-electron resonance (MHz)'); kgrid; axis('tight');
kylabel('$S_\textrm{z}$ expectation value on $^{1}$H'); 
subplot(2,2,2); plot(linspace(14.0,15.5,100),real(answer(101:200,1))); 
kxlabel('Microwave frequency offset from free-electron resonance (MHz)'); kgrid; axis('tight');
kylabel('$S_\textrm{z}$ expectation value on $^{1}$H'); 
subplot(2,2,3); plot(linspace(144.0,145.5,100),real(answer(1:100,2))); 
kxlabel('Microwave frequency offset from free-electron resonance (MHz)'); kgrid; axis('tight');
kylabel('$S_\textrm{z}$ expectation value on $^{15}$N'); 
subplot(2,2,4); plot(linspace(14.0,15.5,100),real(answer(101:200,2))); 
kxlabel('Microwave frequency offset from free-electron resonance (MHz)'); kgrid; axis('tight');
kylabel('$S_\textrm{z}$ expectation value on $^{15}$N'); 

end

