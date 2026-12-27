% Structure coefficient tables for the associative envelopes of su(mult)
% algebras. Syntax:
%
%    [product_table_left,product_table_right]=ist_product_table(mult)
%
% Parameters:
%
%    mult - multiplicity (number of energy levels) of
%           the spin in question
%
% Outputs:
%
%     product_table_left
%     product_table_right - structure coefficients in
%                           N-by-4 arrays of [n m k value] rows:
%
%           T{n}*E{m}=...+value*E{k}+...  (left table)
%
%           E{m}*T{n}=...+value*E{k}+...  (right table)
%
% Here E{j}=T{j}/norm(T{j},'fro'). Only the acting tensor T{n}
% retains its original scale. Eq. 7.18 in the first edition of
% IK's book omits this normalisation. Indices n, m, and k are
% one-based; lm2lin and lin2lm convert between single and double
% indices.
%
% Note: only nonzero coefficients are stored. Projection conservation,
%       the rank triangle, and odd rank sums at zero projections eliminate
%       analytically forbidden products before contraction. Cached tables
%       use the same coordinate format; spin-1/2 is hard-coded.
%
% hannah.hogben@chem.ox.ac.uk
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=ist_product_table.m>

function [product_table_left,product_table_right]=ist_product_table(mult)

% Check consistency
grumble(mult);

% Hard-coded for spin-1/2 to avoid an expensive disk hit
if mult==2

    % Left side product table
    product_table_left=[1 1 1  1.0;
                        4 2 1 -0.5;
                        3 3 1  0.5;
                        2 4 1 -0.5;
                        2 1 2  0.5;
                        1 2 2  1.0;
                        3 2 2  0.5;
                        2 3 2 -0.5;
                        3 1 3  0.5;
                        4 2 3  0.5;
                        1 3 3  1.0;
                        2 4 3 -0.5;
                        4 1 4  0.5;
                        4 3 4  0.5;
                        1 4 4  1.0;
                        3 4 4 -0.5];

    % Right side product table
    product_table_right=[1 1 1  1.0;
                         4 2 1 -0.5;
                         3 3 1  0.5;
                         2 4 1 -0.5;
                         2 1 2  0.5;
                         1 2 2  1.0;
                         3 2 2 -0.5;
                         2 3 2  0.5;
                         3 1 3  0.5;
                         4 2 3 -0.5;
                         1 3 3  1.0;
                         2 4 3  0.5;
                         4 1 4  0.5;
                         4 3 4 -0.5;
                         1 4 4  1.0;
                         3 4 4  0.5];
    return;

end

% Retain shipped tables but exclude legacy high-spin lowering results
if mult<=16
    table_file=[mfilename('fullpath') '_' num2str(mult) '.mat'];
else
    table_file=[mfilename('fullpath') '_cg_' num2str(mult) '.mat'];
end

% Check the cache
if exist(table_file,'file')
    
    % Lift data from the cache if the file is already available
    load(table_file,'product_table_left','product_table_right');
    
else
    
    % Get IST operators
    T=irr_sph_ten(mult);

    % Precompute norms
    norms=zeros(mult^2,1);
    for n=1:mult^2
        norms(n)=sqrt(hdot(T{n},T{n}));
    end
    
    % Get tensor ranks and projections in the existing linear order
    [ranks,projs]=lin2lm(0:mult^2-1);

    % Bound storage by projection conservation before evaluating products
    capacity=0;
    for k=1:mult^2
        for m=1:mult^2
            capacity=capacity+nnz(projs==projs(k)-projs(m));
        end
    end
    product_table_left=zeros(capacity,4);
    product_table_right=zeros(capacity,4);
    left_count=0; right_count=0;

    % Populate only angular-momentum-allowed product coefficients
    for k=1:mult^2

        % Loop over the input basis states
        for m=1:mult^2

            % Project both multiplication orders onto the output state
            for n=1:mult^2

                % Enforce projection conservation and the rank triangle
                if (projs(k)~=projs(n)+projs(m))||...
                   (ranks(k)<abs(ranks(n)-ranks(m)))||...
                   (ranks(k)>ranks(n)+ranks(m))
                    continue;
                end

                % Odd rank sums vanish when all three projections are zero
                if (projs(n)==0)&&(projs(m)==0)&&(projs(k)==0)&&...
                   (mod(ranks(n)+ranks(m)+ranks(k),2)~=0)
                    continue;
                end

                % Left product action: carefully tiptoe around extreme norms
                left_value=norms(n)*hdot((T{k}/norms(k)),...
                                        (T{n}/norms(n))*(T{m}/norms(m)));

                % Right product action: carefully tiptoe around extreme norms
                right_value=norms(n)*hdot((T{k}/norms(k)),...
                                         (T{m}/norms(m))*(T{n}/norms(n)));

                % Store nonzero coefficients without a numerical cutoff
                if left_value~=0
                    left_count=left_count+1;
                    product_table_left(left_count,:)=[n m k left_value];
                end
                if right_value~=0
                    right_count=right_count+1;
                    product_table_right(right_count,:)=[n m k right_value];
                end

            end

        end

    end

    % Discard unused capacity
    product_table_left=product_table_left(1:left_count,:);
    product_table_right=product_table_right(1:right_count,:);

    % Try to save a cache record, but do not insist
    try
        save(table_file,'product_table_left',...
                        'product_table_right','-v7.3'); drawnow;
    catch
        warning('Spinach directory appears to be write-protected');
    end

end

end

% Consistency enforcement
function grumble(mult)
if (numel(mult)~=1)||(~isnumeric(mult))||...
   (~isreal(mult))||(mult<2)||(mod(mult,1)~=0)
    error('mult must be a real integer greater than 1.');
end
end

% According to Oxford Chemistry folklore, Peter Atkins has once asked the
% following question at an interview for a Lecturer post: "What is it that
% you have done that a technician would not do?". The candidate produced a
% reasonable answer to the effect that a technician would not have the re-
% quired skills. A better answer was suggested by an interview committee 
% member some time later: "And what is it that you, Atkins, have done that
% a journalist would not do?"

