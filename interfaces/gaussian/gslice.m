% Prepares Gaussian property inputs from a scan log and a header
% file selected interactively. For each -- Stationary point found.
% marker, uses the nearest preceding Standard orientation: block
% without checking whether the stationary point is a minimum.
% Selected atomic numbers must be integers from 1 to 111 (H to Rg).
% Edit the hard-coded Windows paths as appropriate.
%
% Syntax:
%
%                   gslice()
%
% Note: use a fresh working directory. Existing g16_input_N.gjf
%       files are overwritten for the geometries exported, and
%       compute.bat is overwritten even if no markers are found.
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
minima=[];
for n=1:length(g03_output)
    if strcmp(deblank(g03_output(n)),'-- Stationary point found.')
        minima=[minima n]; %#ok<AGROW>
    end
end
disp(['slice: ' num2str(length(minima)) ' stationary point flags found.']);
               
% Locate standard orientation entry points
std_geom_start=[];
for n=minima
    for k=n:-1:1
        if strcmp(deblank(g03_output(k)),'Standard orientation:')
            std_geom_start=[std_geom_start k+5]; %#ok<AGROW>
            break
        end
    end
end
disp(['slice: ' num2str(length(std_geom_start)) ' standard orientation headers located.']);

% Locate standard orientation end points
std_geom_end=[];
for n=std_geom_start
    for k=n:length(g03_output)
        if strcmp(deblank(g03_output(k)),'---------------------------------------------------------------------')
            std_geom_end=[std_geom_end k-1]; %#ok<AGROW>
            break
        end
    end
end
disp(['slice: ' num2str(length(std_geom_start)) ' standard orientation footers located.']);

% Read the standard orientations
coord_blocks=cell(length(std_geom_start),1);
for n=1:length(std_geom_start)

    % Read the coordinate rows
    coord_blocks{n}=zeros(std_geom_end(n)-std_geom_start(n),6);
    for k=std_geom_start(n):std_geom_end(n)
        coord_blocks{n}(k-std_geom_start(n)+1,:)=cell2mat(textscan(g03_output{k},'%n %n %n %n %n %n'));
    end

    % Check all symbol indices before opening any output files
    z=coord_blocks{n}(:,2);
    row=find((z<1)|(z>numel(periodic_table))|(z~=fix(z)),1);
    if ~isempty(row)
        error('geometry %d, row %d: unsupported atomic number %.17g.',n,row,z(row));
    end

end

% Get the header
[g03_header,g03_header_path]=uigetfile('*.*','Gaussian header');
header=textread([g03_header_path g03_header],'%s','delimiter','\n'); %#ok<DTXTRD>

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

