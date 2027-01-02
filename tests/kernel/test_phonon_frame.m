% Test: kernel/phonon_frame | Spin-phonon carrier averaging
% Checks mode derivatives against electron projection sectors. Syntax:
%
%                    result=test_phonon_frame()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% talos@spindynamics.org

function result=test_phonon_frame()

% Describe the regression target
result=new_test_result('kernel/phonon_frame','Spin-phonon carrier averaging',...
                       'Modulation must conserve total rotating electron projection.');

% Couple a vibration to two electrons and a laboratory proton
sys.isotopes={'E','E','1H','V3'};
bas.formalism='zeeman-hilb';
bas.approximation={'none'};
inter.modes.frqs={[],[],[],1e6};
inter.modes.zeeman_mod=cell(4);
inter.modes.zeeman_mod{4,4}={{[100 0 100],[],[100 0 0],[]},[]};
tensors=cell(4);
tensors{1,2}=diag([100 0 0]);
tensors{1,3}=[0 0 100;0 0 0;100 0 0];
inter.modes.coupling_mod=cell(4);
inter.modes.coupling_mod{4,4}={tensors,[]};

% Compare modulation alone, excluding diagonal Zeeman and mode energies
for b=[0 1]

    % Build both Hamiltonians
    sys.magnet=b;
    spin_system=test_spin_system(sys,inter,bas);
    H=hamiltonian(assume(spin_system,'labframe'));
    R=hamiltonian(assume(spin_system,'spin-phonon'));
    H=H-diag(diag(H));
    R=R-diag(diag(R));

    % Check the laboratory electron flip between mode levels zero and one
    result=test_close(result,'laboratory flip',full(H(1,14)),150*pi/sqrt(2),...
                      1e-10,1e-12,'the proton contributes half the hyperfine derivative');

    % Project onto equal total electron Zeeman energies
    z=b*full(diag(operator(spin_system,'Lz',1)+operator(spin_system,'Lz',2)));
    result=test_close(result,'carrier average',R,H.*(z==z.'),1e-10,1e-12,...
                      'electron flip-flops and laboratory nuclear transitions survive');

end

% A full Zeeman override restores the transverse derivative
sys.isotopes={'E','V3'};
sys.magnet=1;
inter.modes=struct();
inter.modes.frqs={[],1e6};
inter.modes.zeeman_mod=cell(2);
inter.modes.zeeman_mod{2,2}={{[1e5 0 0],[]},[]};
s=test_spin_system(sys,inter,bas);
H=hamiltonian(assume(s,'labframe'));
s=assume(s,'spin-phonon');
R=hamiltonian(s);
F=hamiltonian(dictum(s,1,'full'));
result=test_close(result,'transverse derivative',[R(1,5) F(1,5)],[0 H(1,5)],0,1e-12,...
                  'only the rotating frame removes the electron flip');

end

