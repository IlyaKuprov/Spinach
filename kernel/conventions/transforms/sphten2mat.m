% Converts the nine components of the irreducible spherical tensor re-
% presentation of an interaction tensor into the Cartesian representa-
% tion with a 3x3 matrix. The conventions are matched to Equation (18)
% of the paper by Len Mueller (http://dx.doi.org/10.1002/cmr.a.20224).
%
% Spherical tensor components should be listed in the following order:
%
% rank 0: (0,0)
% rank 1: (1,1) (1,0) (1,-1)
% rank 2: (2,2) (2,1) (2,0) (2,-1) (2,-2)
%
% These are spatial components in decreasing q order, not general
% single-spin operator coefficients. For a symmetric traceless
% quadratic interaction, the rank 2 components directly multiply
% the corresponding operators from irr_sph_ten. Syntax:
%
%                    M=sphten2mat(rank0,rank1,rank2)
%
% Parameters:
%
%   rank0      - isotropic component, trace(M)/3
%
%   rank1      - three antisymmetric components, q=1 to -1
%
%   rank2      - five symmetric traceless components, q=2 to -2
%
% Use [] for any omitted rank. Row and column vectors are accepted.
%
% Outputs:
%
%   M          - 3x3 interaction tensor
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=sphten2mat.m>

function M=sphten2mat(rank0,rank1,rank2)

% Check the input
grumble(rank0,rank1,rank2)

% Preallocate the answer
M=zeros(3);

% Rank 0 component
if ~isempty(rank0), M=M+rank0*eye(3); end

% Rank 1 components
if exist('rank1','var')&&~isempty(rank1)
    M=M-(1/2)*[0 0 -1; 0 0 -1i; 1 1i 0]*rank1(1);
    M=M+(1/sqrt(2))*[0 -1i 0; 1i 0 0; 0 0 0]*rank1(2);
    M=M-(1/2)*[0 0 -1; 0 0 1i; 1 -1i 0]*rank1(3);
end

% Rank 2 components
if exist('rank2','var')&&~isempty(rank2)

    % Add the five rank-two contributions
    M=M+(1/2)*[1 1i 0; 1i -1 0; 0 0 0]*rank2(1);
    M=M-(1/2)*[0 0 1; 0 0 1i; 1 1i 0]*rank2(2);
    M=M+(1/sqrt(6))*[-1 0 0; 0 -1 0; 0 0 2]*rank2(3);
    M=M+(1/2)*[0 0 1; 0 0 -1i; 1 -1i 0]*rank2(4);
    M=M+(1/2)*[1 -1i 0; -1i -1 0; 0 0 0]*rank2(5);

end

end

% Consistency enforcement
function grumble(rank0,rank1,rank2)
if (~isnumeric(rank0))||(~isnumeric(rank1))||(~isnumeric(rank2))
    error('all inputs must be vectors.');
end
if (numel(rank0)~=1)&&(~isempty(rank0))
    error('the first input must either be empty or have exactly one element.');
end
if (numel(rank1)~=3)&&(~isempty(rank1))
    error('the second input must either be empty or have exactly three elements.');
end
if (numel(rank2)~=5)&&(~isempty(rank2))
    error('the third input must either be empty or have exactly five elements.');
end
end

% When you're young, you look at television and think "there's a conspi-
% racy - the networks have conspired to dumb us down". But when you get
% a little older, you realize that's not true. The networks are in busi-
% ness to give people exactly what they want. That's a far more depres-
% sing thought.
%
% Steve Jobs

