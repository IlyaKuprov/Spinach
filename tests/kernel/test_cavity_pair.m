% Test: kernel/cavity_pair | Cavity spin exchange
% Checks static spin exchange at fixed photon number. Syntax:
%
%                 result=test_cavity_pair()
%
% Outputs:
%
%    result - checks for unequal and matching spin carriers
%
% talos@spindynamics.org

function result=test_cavity_pair()

% Specify a proton-resonant mode coupled to the first spin only
result=new_test_result('kernel/cavity_pair','Cavity spin exchange',...
                       'Static flip-flops require matching signed carriers.');
sys.magnet=1;
sys.isotopes={'1H','13C','C5'};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
inter.modes.frqs={[],[],spin('1H')/(2*pi)};
inter.modes.exchange=cell(3);
inter.modes.exchange{1,3}=1e4;
inter.coupling.matrix=cell(3);
inter.coupling.matrix{1,2}=diag([200 200 -100]);

% In vacuum only the longitudinal part of each tensor survives
s=assume(test_spin_system(sys,inter,bas),'cavity');
[H,Q]=hamiltonian(s);
vac=[1 6 11 16];
zz=diag([1 -1 -1 1])/4;
result=test_close(result,'isotropic',H(vac,vac),2*pi*100*zz,0,1e-12,...
                  'the scalar coupling retains only LzSz');
A=orientation(Q,[0 0 0]);
result=test_close(result,'anisotropic',A(vac,vac),-2*pi*200*zz,0,1e-12,...
                  'the traceless part also retains only LzSz');

% Restore the scalar flip-flop explicitly
s=dictum(s,1,'full');
s=dictum(s,2,'full');
H=hamiltonian(dictum(s,[1 2],'strong'));
result=test_close(result,'laboratory pair',H(6,11),2*pi*50,0,1e-12,...
                  'explicit laboratory assumptions must restore J/2');

% Equal carriers need no override
sys.isotopes{2}='1H';
H=hamiltonian(assume(test_spin_system(sys,inter,bas),'cavity'));
result=test_close(result,'matching carriers',H(6,11),2*pi*50,0,1e-12,...
                  'proton exchange must survive in the common frame');

end

