% Test: interfaces/protein_hg | Serine hydroxyl exclusion
% Check residue-specific HG filtering during protein import. Syntax:
%
%                        result=test_protein_hg()
%
% Outputs:
%
%     result - regression checks for HG selection and shifts
%
% talos@spindynamics.org

function result=test_protein_hg()

% Describe the selection contract
result=new_test_result('interfaces/protein_hg','Serine hydroxyl exclusion',...
                       'serine HG is excluded but leucine HG is retained.');

% Supply two identically named protons in different residues
work_dir=tempname; mkdir(work_dir);
cleanup=onCleanup(@()rmdir(work_dir,'s'));
pdb_file=fullfile(work_dir,'fixture.pdb');
bmrb_file=fullfile(work_dir,'fixture.bmrb');
writelines(["ATOM 140 HG LEU A 1 0.0 0.0 0.0 1.00 0.00";...
            "ATOM 326 HG SER A 2 4.0 0.0 0.0 1.00 0.00";...
            "ATOM 327 CA SER A 2 6.0 0.0 0.0 1.00 0.00"],pdb_file);

% Check both assigned and unassigned hydroxyl protons
options.select=[140 326]; options.pdb_mol=1;
records=["1 1 LEU HG H 1.889 0 1";"2 2 SER CA C 58.0 0 1";"3 2 SER HG H 4.321 0 1"];
for n=2:3

    % Exercise both missing-shift policies
    writelines(records(1:n),bmrb_file);
    for mode={'keep','delete'}

        % Require the serial warning and the surviving leucine shift
        options.noshift=mode{1};
        output=evalc('[sys,inter,aux]=protein(pdb_file,bmrb_file,options);');
        result=test_true(result,'HG selection',contains(output,'dropped: 326')&&...
                         isequal(sys.labels,{'HG'})&&isequal(aux.pdb_aa_typ,{'LEU'})&&...
                         isequal(inter.zeeman.scalar,{1.889}),...
                         'only leucine HG should survive the selection');

    end

end

end

