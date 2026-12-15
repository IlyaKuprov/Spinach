% Projected Hahn echo of the two-nucleus SiC divacancy regression model.
% Syntax:
%
%             [answer,diagnostics]=cce_sic_small()
%
% Outputs:
%
%    answer      - normalised complex signal column
%
%    diagnostics - calculation diagnostics structure with one entry per time point
%
% ilya.kuprov@weizmann.ac.il

function [answer,diagnostics]=cce_sic_small()

% Magnet and isotopes
sys.magnet=0.01;
sys.isotopes={'E','13C','29Si'};
sys.output='hush';
sys.parallel={'local',1};
sys.tols.cce_atol=1e-8;
sys.tols.cce_rtol=1e-8;
sys.tols.cce_mem=2^28;

% Coordinates in Angstrom, zero electron g, nuclear shifts in ppm
inter.coordinates={[0 0 0];[4 0 1];[0 5 2]};
inter.zeeman.matrix=repmat({zeros(3)},1,3);
inter.coupling.matrix=cell(3);

% Explicit illustrative hyperfine and bath coupling tensors in Hz
inter.coupling.matrix{1,2}=[0 0 0;0 0 0;15000 0 8000].';
inter.coupling.matrix{1,3}=[0 0 0;0 0 0;9000 0 -4000].';
inter.coupling.matrix{2,3}=diag([250 250 -500]);

% Coordinates define the toy geometry; all couplings above are explicit
inter=rmfield(inter,'coordinates');

% Projected transition and total echo times in seconds
parameters.observed=1;
parameters.cce.bath_spins=2:3;
parameters.transition.spins=1;
parameters.transition.ms=[1/2 -1/2];
parameters.times=linspace(0,200e-6,41);
parameters.cce.order=2;
parameters.cce.approximation='projected';

% Execute the named Hahn echo through the cluster-expansion context
spin_system=create(sys,inter);
[answer,diagnostics]=clexpn(spin_system,@hahn_echo,parameters,'labframe');

end

