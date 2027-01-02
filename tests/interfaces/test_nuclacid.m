% Test: interfaces/nuclacid | Ribose proton assignment
% Checks hydroxyl and phosphate oxygen exclusion and DNA proton retention. Syntax:
%
%                    result=test_nuclacid()
%
% Outputs:
%
%     result - proton identity, shift, and coupling checks
%
% talos@spindynamics.org

function result=test_nuclacid()

% Describe the assignment contract
result=new_test_result('interfaces/nuclacid','Ribose proton assignment',...
                       'only carbon-bound sugar protons receive the supplied shifts.');

% Use a ribose fragment with conventional and legacy proton names
pdb_file=[tempname '.pdb'];
shift_file=[tempname '.txt'];
cleanup=onCleanup(@()delete(pdb_file,shift_file));
atoms=["ATOM     26  C2' GUA     1       5.680  -0.199  -2.100  1.00  0.00      A";...
       "ATOM     27  H2' GUA     1       6.341   0.611  -1.802  1.00  0.00      A";...
       "ATOM     28  O2' GUA     1       6.381  -1.306  -2.631  1.00  0.00      A";...
       "ATOM     29 HO2' GUA     1       6.565  -1.110  -3.550  1.00  0.00      A";...
       "ATOM     30  C3' GUA     1       4.766  -0.586  -0.954  1.00  0.00      A";...
       "ATOM     31  H3' GUA     1       4.431   0.272  -0.373  1.00  0.00      A";...
       "ATOM     34  OP1 GUA     2       6.720  -2.010   2.009  1.00  0.00      A";...
       "ATOM     35  OP2 GUA     2       5.268   0.103   1.921  1.00  0.00      A"];
shifts=sprintf("1\tC2'\t112.571\n1\tH2'\t4.956\n1\tC3'\t112.361\n1\tH3'\t4.755");
options.deut_list={};
options.noshift='keep';

% Retain the conventional ribose proton but not the hydroxyl
writelines(atoms,pdb_file);
writelines(shifts,shift_file);
[sys,inter]=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'ribose',isequal(sys.labels,{'GUA(1):C2p','GUA(1):H2p','GUA(1):C3p','GUA(1):H3p'})&&...
                 isequal(inter.zeeman.scalar{2},4.956)&&isequal(inter.coupling.scalar{1,2},180)&&...
                 isequal(inter.coupling.scalar{2,4},5.82),'retain the assigned carbon proton and its couplings');

% A shift for the legacy hydroxyl must not transfer to the carbon proton
atoms(2)=replace(atoms(2),"  H2'"," H2''");
atoms(4)=replace(atoms(4),"HO2'"," H2'");
writelines(atoms,pdb_file);
options.noshift='delete';
sys=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'missing shift',numel(sys.labels)==3,'H2″ needs its own shift');

% The same ribose in legacy notation must give the same couplings
writelines([shifts;sprintf("1\tH2''\t4.8")],shift_file);
[sys,legacy]=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'legacy ribose',strcmp(sys.labels{2},'GUA(1):H2pp')&&...
                 isequal(legacy.zeeman.scalar{2},4.8)&&isequal(legacy.coupling.scalar,inter.coupling.scalar),...
                 'the legacy carbon proton keeps its own shift and ribose couplings');

% Replace the hydroxyl with a second carbon proton
atoms(3)="ATOM     28  H2'  DG     1       6.208  -1.034  -2.500  1.00  0.00      A";
writelines(replace(atoms(1:3),"GUA"," DG"),pdb_file);
[sys,inter]=nuclacid(pdb_file,shift_file,options);
result=test_true(result,'deoxyribose',isequal(sys.labels,{'DG(1):C2p','DG(1):H2pp','DG(1):H2p'})&&...
                 isequal(inter.zeeman.scalar,{112.571,4.8,4.956}),...
                 'both DNA protons keep their own assignments');

end

