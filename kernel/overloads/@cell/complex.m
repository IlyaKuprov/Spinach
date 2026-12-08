% A shorthand for making all elements of a cell array complex.
% Syntax:
%                        A=complex(A)
%
% Parameters:
%
%    A   -  a cell array of numeric objects
%
% Outputs:
%
%    A   -  a cell array of numeric objects
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=cell/complex.m>

function A=complex(A)

% Convert each cell entry to complex form
for n=1:numel(A)
    A{n}=complex(A{n});
end

end

% It is not your paintings I like, it
% is your painting. 
%
% Albert Camus

