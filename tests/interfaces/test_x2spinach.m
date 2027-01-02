% Test: interfaces/x2spinach | SpinXML electron Zeeman data
% At one tesla a free electron has its base frequency and unit
% dipolar scaling. A proton three angstroms away must therefore
% retain its point dipole coupling with spin-orbit corrections.
% Syntax:
%
%                    result=test_x2spinach()
%
% Outputs:
%
%    result - regression checks and explanatory messages

function result=test_x2spinach()

% State the physical contract
result=new_test_result('interfaces/x2spinach','SpinXML electron Zeeman data',...
                       'Missing g-tensors must not suppress electron interactions.');

% Prepare a coordinate pair and optional Zeeman records
file_name=[tempname() '.xml'];
spins=['<spin_system><spin id="1" isotope="E"><coordinates x="0" y="0" z="0"/></spin>'...
       '<spin id="2" isotope="1H"><coordinates x="3" y="0" z="0"/></spin>'];
shift=['<interaction id="1" kind="shift" spin_a="2" units="ppm">'...
       '<scalar iso="5"/></interaction>'];
gtensor=['<interaction id="2" kind="gtensor" spin_a="1" units="bohr">'...
         '<scalar iso="2.1"/></interaction>'];

% Import coordinates without Zeeman data
writelines(string([spins '</spin_system>']),file_name);
remove_file=onCleanup(@()delete(file_name));
[sys,inter]=x2spinach(file_name,{});
sys.magnet=1;
sys.parallel={'processes',1};
sys.disable={'hygiene'};
sys.enable={'sodd'};
sys.output='hush';
spin_system=create(sys,inter);

% The default tensors are exact copies of the magnet and identity matrices
result=test_true(result,'free electron',...
                 isequal(spin_system.inter.zeeman.ddscal{1},eye(3))&&...
                 isequal(spin_system.inter.zeeman.matrix{1},spin_system.inter.basefrqs(1)*eye(3))&&...
                 ~isempty(spin_system.inter.coupling.matrix)&&...
                 any(spin_system.inter.coupling.matrix{1,3},'all'),...
                 'The free electron precesses and couples to the proton.');

% A nuclear shift alone must not imply a zero electron g-tensor
writelines(string([spins shift '</spin_system>']),file_name);
rejected=false();
try
    x2spinach(file_name,{});
catch err
    rejected=contains(err.message,'missing electron g-tensor');
end
result=test_true(result,'partial data',rejected,...
                 'With Zeeman data every electron requires a g-tensor.');

% Explicit isotropic tensors must survive unchanged
writelines(string([spins shift gtensor '</spin_system>']),file_name);
[~,inter]=x2spinach(file_name,{});
result=test_true(result,'complete data',...
                 isequal(inter.zeeman.matrix,{2.1*eye(3),5*eye(3)}),...
                 'Both supplied tensors retain their original units.');

% Assign a single shift after importing a purely nuclear system
writelines("<spin_system><spin id='1' isotope='1H'/><spin id='2' isotope='13C'/></spin_system>",file_name);
[~,inter]=x2spinach(file_name,{});
inter.zeeman.matrix{1}=5*eye(3);
result=test_true(result,'nuclear shifts',isequal(inter.zeeman.matrix,{5*eye(3),[]}),...
                 'The unassigned carbon shift must retain its cell.');

end

