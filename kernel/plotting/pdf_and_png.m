% Drops publisher quality PDF and PNG files of the current
% figure into the current directory. Syntax:
%
%                  pdf_and_png(file_name)
%
% Parameters:
%
%    file_name - character string without extension
%
% Output:
%
%    this function writes two files
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=pdf_and_png.m>

function pdf_and_png(file_name)

% Check consistency
grumble(file_name);

% Write the PDF file
exportgraphics(gcf,[file_name '.pdf'],'ContentType','Vector');

% Write the PNG file
exportgraphics(gcf,[file_name '.png'],'Resolution',1200);

end

% Consistency enforcement
function grumble(file_name)
if (~(ischar(file_name)&&isrow(file_name)))&&(~(isstring(file_name)&&isscalar(file_name)))
    error('file_name must be a character vector or string scalar.');
end
end

% If it doesn't work horizontally as prose,
% it probably
% won't work
% any better
% vertically
% pretending
% to be poetry.
%
% Robert Brault

