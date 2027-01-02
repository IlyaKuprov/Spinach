% Test: kernel/chi_scales | Molecular susceptibility scales
% Checks the Curie tensor, hyperfine conversion, and the volume of
% one occupied voxel in a distributed-centre PCS fit. Syntax:
%
%                       result=test_chi_scales()
%
% Outputs:
%
%      result - susceptibility and shift comparisons

function result=test_chi_scales()

% Build a single electron with the standard physical constants
result=new_test_result('kernel/chi_scales','Molecular susceptibility scales',...
                       'The forward and inverse PCS models must use the same density units.');
sys.magnet=1;
sys.isotopes={'E'};
inter.temperature=298;
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
s=test_spin_system(sys,inter,bas);

% A spin half has mean square projection one quarter along each axis
g=diag([2 2.1 2.2]);
chi=1e30*s.tols.mu0*s.tols.muB^2*(g*g')/(4*s.tols.kbol*inter.temperature);
result=test_close(result,'Curie law',g2chi(g,inter.temperature,0.5),chi,1e-14,1e-14,...
                  'the Curie response is per molecule in cubic Angstroms');

% A traceless hyperfine tensor contributes no contact shift
A=diag([1 0 -1]);
ref=1e-28*trace(A*chi)/(3*spin('1H')*s.tols.hbar*s.tols.mu0);
result=test_close(result,'PCS',hfc2pcs(A,chi,'1H'),ref,1e-12,1e-12,...
                  'the Gauss and cubic Angstrom conversion gives ppm');
result=test_close(result,'PMS',hfc2pms(A,chi,'1H'),ref,1e-12,1e-12,...
                  'the total shift agrees in the absence of contact');

% A dipolar hyperfine tensor must give the direct geometrical shift
A=xyz2hfc([0 0 0],[1 2 1],'15N');
[~,shift]=hfc2pms(A,chi,'15N');
result=test_close(result,'dipolar shift',shift,xyz2pms([1 2 1],[0 0 0],chi),1e-10,1e-12,...
                  'the hyperfine and geometrical dipole scales must agree');

% A two-by-one-by-one Angstrom voxel requires density 1/2 for unit mass
cube=zeros(7,7,7);
cube(4,4,4)=1;
ranges=[-6 6 -3 3 -3 3];
xyz=[1 2 2;3 2 1;0 1 2;1 0 2;1 2 0;2 1 2;0 2 1;1 0 1;2 1 0;2 0 0;0 2 0;0 0 2];
chi=[0.12 0.015 -0.042;0.015 0.067 0.006;-0.042 0.006 -0.187];
xyz=xyz.*[2 1 1];
pcs=kpcs(cube/2,chi,ranges,xyz,'fft');

% Fit a non-unit source, allowing for finite-difference optimisation error
fit=chi_eff(3*cube,ranges,xyz,pcs);
result=test_close(result,'voxel volume',fit,chi,1e-5,0,...
                  'the voxel volume and supplied mass must both enter the density normalisation');

end

