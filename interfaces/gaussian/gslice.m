% Prepares Gaussian property inputs from a scan log and a header
% file selected interactively. For each -- Stationary point found.
% marker, uses the nearest preceding Standard orientation: block
% after the previous marker, without checking whether the
% stationary point is a minimum.
% Edit the hard-coded Windows paths as appropriate.
%
% Syntax:
%
%                   gslice()
%
% Note: a scan without markers or with a missing or incomplete
%       orientation is rejected before export. Use a fresh working
%       directory: export overwrites compute.bat and the numbered
%       g16_input_N.gjf files for the geometries exported.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=gslice.m>

function gslice()

% Assign atomic symbols
periodic_table={'H','He','Li','Be','B','C','N','O','F','Ne','Na','Mg','Al','Si','P','S','Cl','Ar',...
                'K','Ca','Sc','Ti','V','Cr','Mn','Fe','Co','Ni','Cu','Zn','Ga','Ge','As','Se','Br',...
                'Kr','Rb','Sr','Y','Zr','Nb','Mo','Tc','Ru','Rh','Pd','Ag','Cd','In','Sn','Sb','Te',...
                'I','Xe','Cs','Ba','La','Ce','Pr','Nd','Pm','Sm','Eu','Gd','Tb','Dy','Ho','Er','Tm',...
                'Yb','Lu','Hf','Ta','W','Re','Os','Ir','Pt','Au','Hg','Tl','Pb','Bi','Po','At','Rn',...
                'Fr','Ra','Ac','Th','Pa','U','Np','Pu','Am','Cm','Bk','Cf','Es','Fm','Md','No','Lr',...
                'Rf','Db','Sg','Bh','Hs','Mt','Ds','Rg'};

% Read the log file
[g03_output,g03_output_path]=uigetfile('*.*','Relaxed geometry scan log');
g03_output=textread([g03_output_path g03_output],'%s','bufsize',65536,'delimiter','\n'); %#ok<DTXTRD>

% Locate the stationary point reports
g03_output=strtrim(g03_output);
markers=find(strcmp(g03_output,'-- Stationary point found.'));
if isempty(markers)
    error('no stationary points found in the scan.');
end
disp(['slice: ' num2str(numel(markers)) ' stationary point flags found.']);

% Restrict each geometry to its own scan interval
orientations=strcmp(g03_output,'Standard orientation:');
separator=strcmp(g03_output,repmat('-',1,69));
coord_blocks=cell(numel(markers),1);
previous=0;
for n=1:numel(markers)

    % Select the last orientation since the previous stationary point
    block=previous+find(orientations(previous+1:markers(n)-1),1,'last');
    if isempty(block)
        error('missing standard orientation at scan point %d.',n);
    end

    % Require both header separators, atom rows, and a closing separator
    first=block+5;
    rows=find(separator(first:markers(n)-1),1)-1;
    if isempty(rows)||(rows==0)||~separator(block+1)||~separator(block+4)
        error('incomplete standard orientation at scan point %d.',n);
    end

    % Check each row before any output file is opened
    coord_blocks{n}=zeros(rows,6);
    for k=1:rows
        row=str2double(strsplit(g03_output{first+k-1}));
        if (numel(row)~=6)||~isreal(row)||any(~isfinite(row))
            error('invalid atom record at scan point %d.',n);
        end
        coord_blocks{n}(k,:)=row;
    end

    % Advance to the next scan interval
    previous=markers(n);

end
disp(['slice: ' num2str(numel(markers)) ' standard orientations read.']);

% Get the header
[g03_header,g03_header_path]=uigetfile('*.*','Gaussian header');
header=textread([g03_header_path g03_header],'%s','delimiter','\n'); %#ok<DTXTRD>

% Check all symbol indices before opening any output files
for n=1:numel(coord_blocks)
    z=coord_blocks{n}(:,2);
    row=find((z<1)|(z>numel(periodic_table))|(z~=fix(z)),1);
    if ~isempty(row)
        error('geometry %d, row %d: unsupported atomic number %.17g.',n,row,z(row));
    end
end

% Write the inputs
runscript=fopen('compute.bat','w');
fprintf(runscript,'%s\n','@ECHO OFF');
fprintf(runscript,'%s\n','set GAUSS_EXEDIR=C:\G16W');
fprintf(runscript,'%s\n','set GAUSS_SCRDIR=C:\Temp');
for n=1:length(coord_blocks)

    % Write the header and atomic coordinates for this geometry
    g03_input=fopen(['g16_input_' num2str(n) '.gjf'],'w');
    dump(g03_input,header);
    for k=1:size(coord_blocks{n},1)
        current_line=[periodic_table{coord_blocks{n}(k,2)} '       ' num2str(coord_blocks{n}(k,4:6),'%1.8f  ')];
        fprintf(g03_input,'%s\n',current_line);
    end

    % Terminate the input and append its command to the batch file
    fprintf(g03_input,'%s\n','');
    fclose(g03_input);
    fprintf(runscript,'%s\n',['C:\G16W\g16.exe g16_input_' num2str(n) '.gjf']);

end
fclose(runscript);

end

% File writer subroutine
function dump(file_id,cell_array)
for p=1:length(cell_array)
    fprintf(file_id,'%s\n',cell_array{p});
end
end

% Don't show a half-done job to a fool. 
%
% A Russian saying

