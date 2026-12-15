% Protein data import function. Parses PDB and BMRB data, runs a J-coupl-
% ing guess, a CSA guess and outputs Spinach data structures. Syntax:
%
%            [sys,inter]=protein(pdb_file,bmrb_file,options)
%
% Parameters:
%
%        pdb_file   - string containing the name of the PDB file
%
%       bmrb_file   - string containing the name of the BMRB file
%
% options.select    - 'backbone' imports protein backbone up to
%                     CB and HB, 'backbone-minimal' only imports
%                     the backbone, 'backbone-hsqc' is the same
%                     as backbone, but with GLN and ASN side chain
%                     amide groups included, 'all' imports every-
%                     thing that is assigned in BMRB. If a list of
%                     numbers is supplied, atoms with those serial
%                     numbers in the PDB file are imported; every
%                     number must be present in the file, atoms of
%                     unsupported types (oxygen, sulphur, OH pro-
%                     tons) are dropped with a warning, and those
%                     without a BMRB assignment are kept or dele-
%                     ted according to options.noshift.
%
% options.pdb_mol   - the number of molecule if there are multiple 
%                     molecules in the pdb file 
%
% options.noshift   - 'keep' places unassigned atoms between -1 and
%                     0 ppm, 'delete' removes them from the system
%
% options.deuterate - a cell array of character strings, replaces 
%                     protons with the specified PDB identifiers 
%                     with deuterons; 'non-Me' deuterates every-
%                     thing except methyl groups
%
% options.nh_csa    - peptide bond CSAs differ across literature,
%                     the following options are available:
%
%          'bax' for H:[6.00 0.00 -6.00], N:[-108.0 62.0 46.0] ppm
%          'tcb' for H:[7.00 0.00 -7.00], N:[-125.0 45.0 80.0] ppm
%          'pol' for H:[6.66 0.66 -7.33], N:[ -92.4 34.7 57.7] ppm
%
%                     the default is 'tcb' without csa_file. When
%                     explicitly set with csa_file, guessed amide N/H
%                     tensors override imported anisotropy, with a warning.
%
% options.csa_file  - character string naming a canonical AFNMR CSA
%                     table in ppm: five # comment lines, followed by
%                     four-line blocks (serial name resname resnum, then
%                     three rows of three numbers). Tensors must be finite
%                     and traceless within four-decimal rounding. Full
%                     non-symmetric Gaussian printed rows are kept as
%                     supplied, without transposition or symmetrisation.
%                     Every retained atom must match its PDB serial and
%                     labels; unretained table atoms are allowed. BMRB
%                     isotropic shifts are unchanged; CSA guessing is
%                     disabled unless nh_csa is explicitly specified.
%
% Outputs:
%
%    sys.isotopes          - Nspins x 1 cell array of strings
% 
%    sys.labels            - Nspins x 1 cell array of strings containing 
%                            standard IUPAC protein atom labels
% 
%    inter.coordinates     - Nspins x 3 matrix, Angstrom.
% 
%    inter.zeeman.iso      - Nspins x 1 cell array of numbers, ppm. 
%                            Isotropic chemical shifts go here.
% 
%    inter.zeeman.matrix   - Nspins x 1 cell array of 3x3 matrices, ppm. 
%                            Chemical shift anisotropies go here.
% 
%    inter.coupling.scalar - Nspins x Nspins cell array of scalar coup-
%                            lings, all in Hz.
%
%    aux.pdb_aa_num        - pdb amino acid number for each spin
%
%    aux.pdb_aa_typ        - pdb amino acid type for each spin
%
% ilya.kuprov@weizmann.ac.il
% zenawi.welderufael@soton.ac.uk
% andras_boeszoermenyi@hms.harvard.edu
% matt.walker@soton.ac.uk
% mariagrazia.concilio@sjtu.edu.cn
%
% <https://spindynamics.org/wiki/index.php?title=protein.m>

function [sys,inter,aux]=protein(pdb_file,bmrb_file,options)

% Set defaults
if ~exist('options','var')

    % Keep the first model with all atoms and no deuteration
    options.select='all';
    options.pdb_mol=1;
    options.noshift='keep';
    options.deuterate={};

end
if ~isfield(options,'deuterate')
    options.deuterate={}; 
end

% Check consistency
grumble(pdb_file,bmrb_file,options);

% Parse the PDB file
[pdb_aa_num,pdb_aa_typ,pdb_atom_id,pdb_coords,pdb_ser]=read_pdb_pro(pdb_file,options.pdb_mol);

% Refuse serial numbers absent from the PDB model
if isnumeric(options.select)
    missing_ser=setdiff(options.select,pdb_ser);
    if ~isempty(missing_ser)
        error(['PDB serial numbers not found in the model: ' num2str(missing_ser(:)')]);
    end
end

% Parse the BMRB file
[bmrb_aa_num,bmrb_aa_typ,bmrb_atom_id,bmrb_chemsh]=read_bmrb(bmrb_file);

% Remove oxygens, sulphurs and terminal atoms
kill_mask=ismember(pdb_atom_id,{'O','OE','OE1','OE2','OD1','OD2','OG','OG1','HG1',...
                                'OG2','OH','HH','SD','SG','OXT','O''','O'''''});
pdb_aa_num(kill_mask)=[]; pdb_atom_id(kill_mask)=[];
pdb_aa_typ(kill_mask)=[]; pdb_coords(kill_mask)=[]; pdb_ser(kill_mask)=[];
disp('WARNING: oxygen, sulphur, and OH protons will not appear in the simulation.');

% Warn about selected atoms of unsupported types
if isnumeric(options.select)
    killed_ser=setdiff(options.select,pdb_ser);
    if ~isempty(killed_ser)
        disp(['WARNING: serial numbers refer to unsupported atom types, dropped: ' num2str(killed_ser(:)')]);
    end
end

% Match chemical shifts
pdb_chemsh=cell(numel(pdb_atom_id),1);
disp(' '); disp('############# CHEMICAL SHIFT IMPORT SUMMARY ###############');
for n=1:numel(pdb_atom_id)
    
    % Pull the current amino acid from BMRB
    select_mask=(bmrb_aa_num==pdb_aa_num(n));
    bmrb_atoms=bmrb_atom_id(select_mask);
    bmrb_shifts=bmrb_chemsh(select_mask);
    
    % Make sure amino acid types match
    if ~all(strcmp(pdb_aa_typ{n},bmrb_aa_typ(select_mask)))

        % Report both residue assignments before stopping
        disp(['Amino acid residue ' num2str(n)]);
        disp(['PDB file says  ' pdb_aa_typ{n}]);
        disp('BMRB file says:'); disp(bmrb_aa_typ(select_mask));
        error('Amino acid type mismatch between PDB and BMRB files.');

    end
    
    % Ugly heuristics (sorry!) to match PDB and BMRB data
    if ismember(pdb_atom_id{n},bmrb_atoms)
        
        % If the atom is found, just import the shift
        pdb_chemsh{n}=bmrb_shifts(strcmp(pdb_atom_id{n},bmrb_atoms));
        disp(['Imported chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right')...
                                             pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                         
    elseif strcmp(pdb_atom_id{n},'N')&&(pdb_aa_num(n)==1)
        
        % Ignore the N-terminal amino group nitrogen (usually hard to assign)
        disp(['WARNING: N-terminal NH2 group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'HG'})&&ismember(pdb_aa_typ(n),{'SER'})
        
        % Ignore OH protons in serine (usually rapid exchange)
        disp(['WARNING: OH group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'HG1'})&&ismember(pdb_aa_typ(n),{'THR'})
        
        % Ignore OH protons in threonine (usually rapid exchange)
        disp(['WARNING: OH group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'HB3'})&&ismember('HB2',bmrb_atoms)&&...
           ismember(pdb_aa_typ{n},{'MET','GLU','GLN','LYS','LEU','SER','HIS','ARG'})
        
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HB2',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
        
    elseif ismember(pdb_atom_id{n},{'HB1','HB2','HB3'})&&...
           ismember('HB',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'ALA'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HB',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HG21','HG22','HG23','HG1','HG3'})&&...
           ismember('HG2',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'ILE','THR','VAL','GLU','LYS','PRO','GLN','ARG'})
        
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HG2',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HG11','HG12','HG13','HG2','HG3'})&&...
           ismember('HG1',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'VAL'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HG1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HG13'})&&...
           ismember('HG12',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'ILE'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HG12',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HD11','HD12','HD13','HD2','HD3'})&&...
           ismember('HD1',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'ILE','LEU'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HD1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HD21','HD22','HD23','HD1','HD3'})&&...
           ismember('HD2',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'LYS','LEU','PRO','ARG'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HD2',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HE3'})&&...
           ismember('HE2',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'LYS'})
        
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HE2',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HE1','HE2','HE3'})&&...
           ismember('HE',bmrb_atoms)&&ismember(pdb_aa_typ{n},{'MET'})
       
        % Use the shift reported for one methyl group proton for all three
        pdb_chemsh{n}=bmrb_shifts(strcmp('HE',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'CD2'})&&ismember('CD1',bmrb_atoms)&&ismember(pdb_aa_typ(n),{'PHE','TYR'})
        
        % Use the shift reported for one symmetric aromatic ring position for the other
        pdb_chemsh{n}=bmrb_shifts(strcmp('CD1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'CE2'})&&ismember('CE1',bmrb_atoms)&&ismember(pdb_aa_typ(n),{'PHE','TYR'})
        
        % Use the shift reported for one symmetric aromatic ring position for the other
        pdb_chemsh{n}=bmrb_shifts(strcmp('CE1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HD2'})&&ismember('HD1',bmrb_atoms)&&ismember(pdb_aa_typ(n),{'PHE','TYR'})
        
        % Use the shift reported for one symmetric aromatic ring position for the other
        pdb_chemsh{n}=bmrb_shifts(strcmp('HD1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HE2'})&&ismember('HE1',bmrb_atoms)&&ismember(pdb_aa_typ(n),{'PHE','TYR'})
        
        % Use the shift reported for one symmetric aromatic ring position for the other
        pdb_chemsh{n}=bmrb_shifts(strcmp('HE1',bmrb_atoms));
        disp(['WARNING: replicated chemical shift for ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                                                        pad(num2str(pdb_chemsh{n},'%6.3f'),6,'left') ' ppm']);
                                                    
    elseif ismember(pdb_atom_id{n},{'HH'})&&ismember(pdb_aa_typ(n),{'TYR'})
        
        % Ignore OH protons of tyrosines (usually rapid exchange)
        disp(['WARNING: OH group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'HD1'})&&ismember(pdb_aa_typ(n),{'HIS'})
        
        % Ignore ring NH protons of histidines (usually rapid exchange)
        disp(['WARNING: ring NH group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'NZ','HZ1','HZ2','HZ3'})&&ismember(pdb_aa_typ(n),{'LYS'})
        
        % Ignore side chain amino protons of lysines (usually rapid exchange)
        disp(['WARNING: side chain NH3+ group of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    elseif ismember(pdb_atom_id{n},{'NE','CZ','NH1','NH2','HE','HH11','HH12','HH21','HH22'})&&ismember(pdb_aa_typ(n),{'ARG'})
        
        % Ignore side chain amino protons of arginines (usually rapid exchange)
        disp(['WARNING: side chain nitrogen block of ' pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')' ' ignored.']);
        
    end
    
end

% Estimate J-couplings
scalar_couplings=guess_j_pro(pdb_aa_num,pdb_aa_typ,pdb_atom_id,pdb_coords);

% Estimate chemical shielding anisotropies only when requested
if ~isfield(options,'csa_file')
    CSAs=guess_csa_pro(pdb_aa_num,pdb_atom_id,pdb_coords,options);
else
    CSAs=cell(numel(pdb_atom_id),1);
end

% Assign isotopes and labels
isotopes=cell(1,numel(pdb_atom_id));
for n=1:numel(pdb_atom_id) 
    switch pdb_atom_id{n}(1)
        case 'H'
            isotopes{n}='1H';
        case 'C'
            isotopes{n}='13C';
        case 'N'
            isotopes{n}='15N';
        otherwise
            error('unknown atom type.');
    end
end

% Process atom selection specification
if isnumeric(options.select)
    
    % Import atoms with user-specified PDB serial numbers
    subset=ismember(pdb_ser,options.select);

elseif strcmp(options.select,'backbone')
    
    % Import backbone up to CB and HB
    subset=ismember(pdb_atom_id,{'H','N','C','CA','HA','HA2','HA3',...
                                 'CB','HB','HB1','HB2','HB3'});
    
elseif strcmp(options.select,'backbone-minimal')
    
    % Import minimal backbone
    subset=ismember(pdb_atom_id,{'H','N','C','CA','HA','HA2','HA3'});
    
elseif strcmp(options.select,'backbone-hsqc')
    
    % Import backbone up to CB and HB and also ASN and GLN amide groups
    subset=ismember(pdb_atom_id,{'H','N','C','CA','HA','HA2','HA3','NE2',...
                                 'HE21','HE22','CD','CG','ND2','HD21',...
                                 'HD22','CB','HB','HB1','HB2','HB3'});
                             
elseif strcmp(options.select,'all')
    
    % Import everything
    subset=true(size(pdb_atom_id));

else 
    
    % Complain and bomb out
    error('incorrect subset selection specification.');
    
end

% Find missing chemical shifts
missing_shifts=find(cellfun(@isempty,pdb_chemsh))';
disp(' '); fprintf(2,'############# SUMMARY OF MISSING ASSIGNMENTS ###############\n');

% Process unassigned chemical shifts
if strcmp(options.noshift,'keep')
    
    % Put unassigned spins between -1.0 and 0.0 ppm
    erzatz_shifts=linspace(-1,0,numel(missing_shifts));
    for n=1:numel(missing_shifts)
        fprintf(2,['Missing assignment of ' pdb_aa_typ{missing_shifts(n)} ...
                   '(' num2str(pdb_aa_num(missing_shifts(n)))...
                   ')-' pdb_atom_id{missing_shifts(n)} ...
                   ': the spin is placed at ' num2str(erzatz_shifts(n)) ' ppm.\n']);
        pdb_chemsh{missing_shifts(n)}=erzatz_shifts(n);
    end
    
elseif strcmp(options.noshift,'delete')
    
    % Delete unassigned spins
    for n=missing_shifts
        fprintf(2,['Missing assignment of ' pdb_aa_typ{n}         ...
                   '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ...
                   ': the atom will not appear in the simulation.\n']);
    end
    subset=subset&(~cellfun(@isempty,pdb_chemsh));
    
else
    
    % Complain and bomb out
    error('incorrect value of options.noshift parameter.');
    
end

% Import CSA tensors for retained atoms without changing isotropic shifts
if isfield(options,'csa_file')

    % Check the canonical five-line header and four-line block layout
    csa_lines=splitlines(string(strtrim(fileread(options.csa_file))));
    if (numel(csa_lines)<9)||(~all(startsWith(csa_lines(1:5),'#')))||...
       (mod(numel(csa_lines)-5,4)~=0)
        error('CSA file must have five # comment lines and four-line atom blocks.');
    end

    % Allocate identifiers and full Gaussian-row tensors
    nblocks=(numel(csa_lines)-5)/4;
    csa_ser=zeros(nblocks,1); csa_num=zeros(nblocks,1);
    csa_id=cell(nblocks,1); csa_typ=cell(nblocks,1);
    csa_mat=cell(nblocks,1);
    for n=1:nblocks

        % Read the serial number and original PDB labels
        tokens=strsplit(char(strtrim(csa_lines(4*n+2))));
        if numel(tokens)~=4
            error('CSA atom header must contain serial name resname resnum.');
        end
        csa_ser(n)=str2double(tokens{1}); csa_num(n)=str2double(tokens{4});
        csa_id{n}=tokens{2}; csa_typ{n}=tokens{3};
        if (~isreal(csa_ser(n)))||(~isreal(csa_num(n)))||...
           (~isfinite(csa_ser(n)))||(csa_ser(n)<=0)||(mod(csa_ser(n),1)~=0)||...
           (~isfinite(csa_num(n)))||(mod(csa_num(n),1)~=0)
            error('CSA atom serial and residue numbers must be finite integers, with positive serials.');
        end

        % Read three complete finite rows without transposition
        csa_mat{n}=zeros(3);
        for k=1:3

            % Validate the row before storing it
            tokens=strsplit(char(strtrim(csa_lines(4*n+2+k))));
            values=str2double(tokens);
            if (numel(values)~=3)||(~isreal(values))||(~all(isfinite(values)))
                error('CSA tensor rows must contain three finite real numbers.');
            end
            csa_mat{n}(k,:)=values;

        end

        % Allow only the trace residual from four-decimal rounding
        if abs(trace(csa_mat{n}))>1.5e-4+3*eps(max(abs(diag(csa_mat{n}))))
            error('CSA tensors must be traceless within four-decimal rounding.');
        end

    end

    % Reject ambiguous serial numbers rather than merging atoms
    if numel(unique(csa_ser))~=nblocks
        error('CSA file contains duplicate atom serial numbers.');
    end
    if numel(unique(pdb_ser(subset)))~=nnz(subset)
        error('Retained PDB atoms have ambiguous duplicate serial numbers.');
    end

    % Match serials and labels after selection and missing-shift deletion
    for n=find(subset)'

        % Verify the CSA record against the retained atom
        atom=find(csa_ser==pdb_ser(n));
        if isempty(atom)
            error(['CSA tensor missing for retained PDB atom ' num2str(pdb_ser(n)) '.']);
        end
        if (csa_num(atom)~=pdb_aa_num(n))||...
           (~strcmp(csa_id{atom},pdb_atom_id{n}))||...
           (~strcmp(csa_typ{atom},pdb_aa_typ{n}))
            error(['CSA labels do not match PDB atom ' num2str(pdb_ser(n)) '.']);
        end
        CSAs{n}=csa_mat{atom};

    end

    % Override only amide N/H tensors that the existing estimator supplies
    if isfield(options,'nh_csa')

        % Replace the imported tensors at estimated sites only
        warning('protein:nh_csa_override',...
                'options.nh_csa overrides imported amide N/H anisotropy; isotropic shifts are unchanged.');
        guessed_csa=guess_csa_pro(pdb_aa_num,pdb_atom_id,pdb_coords,options);
        override=ismember(pdb_atom_id,{'N','H'})&(~cellfun(@isempty,guessed_csa));
        CSAs(override)=guessed_csa(override);

    end

end

% Deuterate specified protons
if ~isempty(options.deuterate)

    % Get the gamma ratio
    gamma_ratio=spin('2H')/spin('1H');

    % Deuteration by PDB ID list
    if iscell(options.deuterate)

        % Convert specified protons into deuterons
        for n=1:numel(isotopes)

            % Check both the isotope and the PDB identifier
            if strcmp(isotopes{n},'1H')&&...
               ismember(pdb_atom_id{n},options.deuterate)

                % Assign the isotope
                isotopes{n}='2H';

                % Scale the J-couplings
                for k=1:numel(isotopes)
                    scalar_couplings{k,n}=gamma_ratio*scalar_couplings{k,n};
                    scalar_couplings{n,k}=gamma_ratio*scalar_couplings{n,k};
                end

                % Inform the user
                disp(['Proton ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                      ' replaced by deuterium. Shifts kept, J-couplings scaled down.']);

                % Update the label
                pdb_atom_id{n}(1)='D';

            end

        end

    % Non-methyl deuteration option

    elseif ischar(options.deuterate)&&...
           strcmp(options.deuterate,'non-Me')

        % Convert non-methyl protons into deuterons
        for n=1:numel(isotopes)
            
            % Find methyl protons
            is_methyl_proton=...
            (strcmp(pdb_aa_typ{n},'ALA')&&ismember(pdb_atom_id{n},{'HB1','HB2','HB3'}))||...
            (strcmp(pdb_aa_typ{n},'ILE')&&ismember(pdb_atom_id{n},{'HD11','HD12','HD13','HG21','HG22','HG23'}))||...
            (strcmp(pdb_aa_typ{n},'LEU')&&ismember(pdb_atom_id{n},{'HD11','HD12','HD13','HD21','HD22','HD23'}))||...
            (strcmp(pdb_aa_typ{n},'MET')&&ismember(pdb_atom_id{n},{'HE1','HE2','HE3'}))||...
            (strcmp(pdb_aa_typ{n},'THR')&&ismember(pdb_atom_id{n},{'HG21','HG22','HG23'}))||...
            (strcmp(pdb_aa_typ{n},'VAL')&&ismember(pdb_atom_id{n},{'HG11','HG12','HG13','HG21','HG22','HG23'}));

            % Deuterate all other protons
            if strcmp(pdb_atom_id{n}(1),'H')&&(~is_methyl_proton)

                % Assign the isotope
                isotopes{n}='2H';

                % Scale the J-couplings
                for k=1:numel(isotopes)
                    scalar_couplings{k,n}=gamma_ratio*scalar_couplings{k,n};
                    scalar_couplings{n,k}=gamma_ratio*scalar_couplings{n,k};
                end

                % Inform the user
                disp(['Proton ' pad([pdb_aa_typ{n} '(' num2str(pdb_aa_num(n)) ')-' pdb_atom_id{n} ':'],15,'right') ...
                      ' replaced by deuterium. Shifts kept, J-couplings scaled down.']);

                % Update the label
                pdb_atom_id{n}(1)='D';

            end

        end

    else

        % Complain and bomb out
        error('unknown deuteration pattern specification.');

    end
   
end

% Apply the selection: system
sys.isotopes=isotopes(subset);
sys.labels=pdb_atom_id(subset)';

% Apply the selection: interactions
inter.zeeman.scalar=pdb_chemsh(subset)';
inter.zeeman.matrix=CSAs(subset)';
inter.coupling.scalar=scalar_couplings(subset,subset);
inter.coordinates=pdb_coords(subset);

% Apply the selection: auxiliaries
aux.pdb_aa_num=pdb_aa_num(subset)';
aux.pdb_aa_typ=pdb_aa_typ(subset)';

end

% Consistency enforcement
function grumble(pdb_file,bmrb_file,options)
if ~ischar(pdb_file)
    error('pdb_file must be a character string specifying a file name.');
end
if ~ischar(bmrb_file)
    error('bmrb_file must be a character string specifying a file name.');
end
if ~isfield(options,'select')
    error('options.select switch must be specified.');
end
if isnumeric(options.select)
    if isempty(options.select)||(~isreal(options.select))||...
       (~all(isfinite(options.select),'all'))||...
       (~all(mod(options.select,1)==0,'all'))||...
       (~all(options.select>0,'all'))
        error('numeric options.select must be a non-empty array of positive integer PDB atom serial numbers.');
    end
elseif (~ischar(options.select))||...
       (~ismember(options.select,{'all','backbone','backbone-hsqc',...
                                  'backbone-minimal'}))
    error('invalid value for options.select, please refer to the manual.');
end
if ~isfield(options,'pdb_mol')
    error('options.pdb_mol switch must be specified.');
elseif (~isnumeric(options.pdb_mol))||(~isreal(options.pdb_mol))||...
       (~isscalar(options.pdb_mol))||(~isfinite(options.pdb_mol))||...
       (options.pdb_mol<1)||(mod(options.pdb_mol,1)~=0)
    error('options.pdb_mol must be a positive integer.');
end
if ~isfield(options,'noshift')
    error('options.noshift switch must be specified.');
elseif (~ischar(options.noshift))||...
       (~ismember(options.noshift,{'keep','delete'}))
    error('options.noshift must be ''keep'' or ''delete''.');
end
if isfield(options,'csa_file')
    if (~ischar(options.csa_file))||isempty(options.csa_file)||...
       (~isrow(options.csa_file))||(~isfile(options.csa_file))
        error('options.csa_file must name an existing file as a non-empty character row vector.');
    end
end
if isfield(options,'nh_csa')&&((~ischar(options.nh_csa))||...
   (~ismember(options.nh_csa,{'tcb','bax','pol'})))
    error('options.nh_csa must be ''tcb'', ''bax'', or ''pol''.');
end
if iscell(options.deuterate)
    if ~all(cellfun(@ischar,options.deuterate),'all')
        error('options.deuterate cell array must contain character strings.');
    end
elseif (~ischar(options.deuterate))||(~strcmp(options.deuterate,'non-Me'))
    error('options.deuterate must be a cell array of PDB atom identifiers or ''non-Me''.');
end
end

% We saw that we'd been given a law to live by, a moral law, they called
% it, which punished those who observed it -- for observing it. The more 
% you tried to live up to it, the more you suffered; the more you cheated
% it, the bigger reward you got.
%
% Ayn Rand, "Atlas Shrugged"

