% Reads a labelled 2D COMSOL ASCII field export. Syntax:
%
%           [labels,data]=comsol_fields(file_name)
%
% Parameters:
%
%    file_name - character array naming the export with three
%                metadata lines and a field header after % Nodes:
%
% Outputs:
%
%    labels    - row cell array of unique field names starting
%                with x and y, without units or parameter tags
%
%    data      - numeric matrix with one row per vertex and one
%                column per label, in the units of the export
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=comsol_fields.m>

function [labels,data]=comsol_fields(file_name)

% Check consistency
grumble(file_name);

% Locate the vertex count
fid=fopen(file_name,'r');
cleanup=onCleanup(@()fclose(fid));
line=fgetl(fid);
while ischar(line)&&~startsWith(line,'% Nodes:')
    line=fgetl(fid);
end
if ~ischar(line), error('missing COMSOL node count.'); end
n_nodes=sscanf(line,'%% Nodes: %d',1);

% Skip expression count, description, and length unit
fgetl(fid); fgetl(fid); fgetl(fid);
header=fgetl(fid);
if ~ischar(header)||~startsWith(header,'%')
    error('missing COMSOL field header.');
end

% Strip parenthesised units and parameter assignments such as @ q=4
header=regexprep(header(2:end),'\s+\([^()]*\)|\s+@\s*\w+\s*=\s*\S+','');
labels=strsplit(strtrim(header));
if (numel(labels)<3)||~isequal(labels(1:2),{'x','y'})
    error('expected x and y followed by COMSOL fields.');
end
if numel(unique(labels))~=numel(labels)
    error('duplicate field labels in COMSOL export.');
end

% Keep each numeric row aligned with the field header
data=zeros(n_nodes,numel(labels));
for n=1:n_nodes
    row=sscanf(fgetl(fid),'%f');
    if numel(row)~=numel(labels)
        error('COMSOL row width does not match the field header.');
    end
    data(n,:)=row.';
end

end

% Consistency enforcement
function grumble(file_name)
if ~ischar(file_name)
    error('file_name must be a character string.');
end
end

