% ORCA cube file parser. Extracts the normalised probability density and
% the associated metric information from ORCA spin density in "3D simple
% format" (see ORCA manual). Syntax:
%
%            [density,ext,dx,dy,dz]=ocparse(filename,pad_factor)
%
% Parameters:
%
%    filename   - character string specifying the file to load
%
%    pad_factor - padding factor specifying how many multiples
%                 the array dimension in zeros to add on each 
%                 side of the cube
%
% Outputs:
%
%    density  - probability density cube with dimensions
%               ordered as [X Y Z], normalised by trapezoidal
%               integration over the returned grid
%
%    ext      - grid extents in Angstrom, ordered as
%               [xmin xmax ymin ymax zmin zmax]
%
%    dx,dy,dz - grid steps in the three directions, Angstrom
%
% Ilya Kuprov (ilya.kuprov@weizmann.ac.il)
% Elizaveta Suturina( e.suturina@bath.ac.uk)
% Petra Pikulova (484677@mail.muni.cz)
%
% <https://spindynamics.org/wiki/index.php?title=ocparse.m>

function [density,ext,dx,dy,dz]=ocparse(filename,pad_factor)

% Check consistency
grumble(filename,pad_factor);

% Inform the user
disp('Parsing ORCA cube...');

% Parse the file
A=importdata(filename,' ',4);

% Get the number of points along [x y z]
npts=str2num(A.textdata{2}); %#ok<ST2NM>

% Convert the Z-fastest ORCA grid to [X Y Z] order
density=reshape(abs(A.data),npts([3 2 1]));
density=permute(density,[3 2 1]);

% Get the corner coordinates 
corner_xyz=str2num(A.textdata{3}); %#ok<ST2NM>

% Get the grid spacing vector
dxdydz=str2num(A.textdata{4}); %#ok<ST2NM>
dx=dxdydz(1); dy=dxdydz(2); dz=dxdydz(3);

% Padding puts every original sample inside the trapezoidal endpoints
if pad_factor>0
    total_prob=sum(density,'all')*dx*dy*dz;
else
    total_prob=trapz(trapz(trapz(density)))*dx*dy*dz;
end
density=density/total_prob;

% Compute grid extents
ext=[corner_xyz(1) (corner_xyz(1)+(npts(1)-1)*dx)...
     corner_xyz(2) (corner_xyz(2)+(npts(2)-1)*dy)...
     corner_xyz(3) (corner_xyz(3)+(npts(3)-1)*dz)];
 
% Pad the density with zeros
density=padarray(density,pad_factor*size(density),0,'both');
ext=[ext(1)-npts(1)*dx*pad_factor ext(2)+npts(1)*dx*pad_factor...
     ext(3)-npts(2)*dy*pad_factor ext(4)+npts(2)*dy*pad_factor...
     ext(5)-npts(3)*dz*pad_factor ext(6)+npts(3)*dz*pad_factor];

end

% Consistency enforcement
function grumble(filename,pad_factor)
if (~ischar(filename))||isempty(filename)
    error('filename must be a non-empty character string.');
end
if ~exist(filename,'file')
    error('the file specified as not found.');
end
if (~isnumeric(pad_factor))||(~isreal(pad_factor))||...
   (~isscalar(pad_factor))||(pad_factor<0)||...
   (mod(pad_factor,1)~=0)
    error('pad_factor must be a non-negative real integer.');
end
end

% There is a cult of ignorance in the United States, and there
% has always been. The strain of anti-intellectualism has been
% a constant thread winding its way through our political and
% cultural life, nurtured by the false notion that democracy
% means that 'my ignorance is just as good as your knowledge'. 
%
% Isaac Asimov

