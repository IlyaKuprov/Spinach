% Test: kernel/mode_axes | Cartesian axes of coupling derivatives
% Compare linear and quadratic mode terms with static differences. Syntax:
%
%                    result=test_mode_axes()
%
% Outputs:
%
%     result - checks of ordered spin pairs at zero Euler angles
%
% talos@spindynamics.org

function result=test_mode_axes()

% Set up two distinct spins at zero field
result=new_test_result('kernel/mode_axes','Cartesian axes of coupling derivatives',...
                       'mode derivatives must preserve the static spin order.');
sys.magnet=0; sys.output='hush'; sys.disable={'hygiene','clean-up'};
sys.parallel={'processes',1}; sys.parprops={};
bas.formalism='zeeman-hilb'; bas.approximation={'none'};

% Probe opposite Cartesian assignments and their symmetric sum
xz=zeros(3); xz(1,3)=1;
blocks={xz,xz.',xz+xz.'};
for n=1:numel(blocks)

    % Differentiate the strong static coupling at zero Euler angles
    sys.isotopes={'1H','13C'};
    ref=zeros(4);
    for k=[-1 1]
        inter.coupling.matrix=cell(2);
        inter.coupling.matrix{1,2}=k*blocks{n};
        spin_system=basis(create(sys,inter),bas);
        [H,Q]=hamiltonian(assume(spin_system,'labframe'));
        ref=ref+k*(H+orientation(Q,[0 0 0]))/2;
    end

    % Apply both derivatives to a three-level vibrational mode
    sys.isotopes={'1H','13C','V3'};
    tensors=cell(3); tensors{1,2}=blocks{n};
    vib.modes.frqs={[],[],1000};
    vib.modes.coupling_mod=cell(3);
    vib.modes.coupling_mod{3,3}={tensors,tensors};
    spin_system=basis(create(sys,vib),bas);
    H=hamiltonian(assume(spin_system,'labframe'));

    % Remove the quadrature matrix elements for one and two quanta
    result=test_close(result,['linear ' num2str(n)],sqrt(2)*H(2:3:end,1:3:end),ref,...
                      1e-12,1e-12,'linear coupling must match the static derivative');
    result=test_close(result,['quadratic ' num2str(n)],2*sqrt(2)*H(3:3:end,1:3:end),ref,...
                      1e-12,1e-12,'quadratic coupling must match the static derivative');

end

end

