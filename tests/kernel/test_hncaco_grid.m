% Test: kernel/hncaco_grid | HN(CA)CO constant-time window
% Checks the final 15N sample and the first forbidden increment. Syntax:
%
%                    result=test_hncaco_grid()
%
% Outputs:
%
%     result  - regression test result with explanatory messages

function result=test_hncaco_grid()

% State the timing requirement
result=new_test_result('kernel/hncaco_grid','HN(CA)CO constant-time window',...
                       'the final refocusing delay must be non-negative.');

% Build an amide with alpha and carbonyl carbons
sys.magnet=14.1;
sys.isotopes={'15N','13C','1H','13C'};
sys.labels={'N','CA','H','C'};
inter.zeeman.scalar={110 60 7 180};
inter.coupling.scalar=cell(4);
inter.coupling.scalar{1,3}=92;
inter.coupling.scalar{1,2}=11;
inter.coupling.scalar{2,4}=55;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Place the final nitrogen sample exactly at T
parameters.J_nh=92;
parameters.T=25e-3;
parameters.delta2=3e-3;
parameters.spins={'15N','13C','1H'};
parameters.sweep=[3000 8000 2000];
parameters.offset=[-6500 25000 4000];
parameters.npoints=[76 4 4];
fid=liquid(spin_system,@hncaco,parameters,'nmr');
result=test_true(result,'zero delay',isequal(size(fid.pos_pos),parameters.npoints),...
                 'the endpoint at T must be retained');

% Extend the grid by one dwell time
parameters.npoints(1)=77;
rejected=false;
try
    liquid(spin_system,@hncaco,parameters,'nmr');
catch err
    rejected=contains(err.message,'last 15N evolution time exceeds parameters.T.');
end
result=test_true(result,'negative delay',rejected,...
                 'the first sample beyond T must be rejected');

end

