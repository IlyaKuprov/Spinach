% Wigner coefficients of the potential term W in the symmetrised
% rotational diffusion operator. Syntax:
%
%         xlk=sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c)
%
% Parameters:
%
%     pot_order  - maximum output rank, 2*max(pot_rank)
%
%     pot_rank   - row of even ranks L>=2
%
%     pot_proj   - row of even projections K, 0<=K<=L
%
%     pot_coef   - row of real coefficients in the reduced potential
%                  v=-sum[c(L,K)*D(L,0,K)]. Each K>0 term includes
%                  its -K partner with the same coefficient.
%
%     tau_c      - rotational correlation time in seconds, scalar or
%                  symmetric positive definite 3x3 molecular tensor
%
% Outputs:
%
%     xlk        - cell array of columns for L=0,2,...,pot_order.
%                  xlk{L/2+1}(L+1-K) multiplies D(L,0,K) in W.
%
% Note: for body-fixed derivatives R and diffusion tensor D=inv(6*tau_c),
%       W=sum[D(j,k)*(R(j)v*R(k)v/4-R(j)R(k)v/2)].
%
% Alexey Bogdanov
%
% <https://spindynamics.org/wiki/index.php?title=sle_xlk.m>

function xlk=sle_xlk(pot_order,pot_rank,pot_proj,pot_coef,tau_c)

% Check consistency
grumble(pot_order,pot_rank,pot_proj,pot_coef,tau_c);

% Get the molecular frame diffusion tensor
if isscalar(tau_c)
    tensor=zeros(3,'like',sum(tau_c));
    tensor(1:4:end)=tau_c;
    tau_c=tensor;
end
dten=inv(6*tau_c);

% Keep integer labels from rounding fractional coefficients in the cache key
pot_list=zeros(numel(pot_rank),3,'like',sum(pot_coef));
pot_list(:,1)=pot_rank;
pot_list(:,2)=pot_proj;
pot_list(:,3)=pot_coef;
pot_list=sortrows(pot_list);

% Generate cache record names
own_path=[fileparts(mfilename('fullpath')) filesep];
cache_file=[own_path 'sle_xlk_' md5_hash({pot_order,pot_list,dten}) '.mat'];
table_file=[own_path 'sle_3j_order_' num2str(pot_order) '.mat'];

% Check the cache
xlk=read_record(cache_file,'xlk');
if isempty(xlk)

    % Get the maximum rank of the potential terms
    xlk=cell(1,pot_order/2+1);
    rank_max=numel(xlk)-1;

    % Check the Wigner 3j symbol cache
    w3j=read_record(table_file,'w3j');
    if isempty(w3j)

        % Preallocate the table, indices are L1/2+1, L2/2+1, L/2+1, rank_max+1-K1, rank_max+1-K2
        w3j=zeros(rank_max/2+1,rank_max/2+1,pot_order/2+1,2*rank_max+1,2*rank_max+1);

        % Tabulate the symbols (L1 L2 L; K1 K2 -K1-K2) for all allowed rank triplets
        for rank_1=0:2:rank_max
            for rank_2=0:2:rank_max
                for rank_3=abs(rank_1-rank_2):2:(rank_1+rank_2)
                    for proj_1=-rank_1:rank_1
                        for proj_2=-rank_2:rank_2
                            if abs(proj_1+proj_2)<=rank_3
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1-proj_1,rank_max+1-proj_2)=...
                                    wigner_3j(rank_1,proj_1,rank_2,proj_2,rank_3,-(proj_1+proj_2));
                            end
                        end
                    end
                end
            end
        end

        % Publish only a complete cache record
        write_record(table_file,'w3j',w3j);

    end

    % Preallocate the coefficients
    for n=1:numel(xlk)
        xlk{n}=zeros(4*(n-1)+1,1,'like',dten(1)*pot_list(1,3));
    end

    % Get the distinct ranks of the potential terms
    pot_ranks=unique(pot_list(:,1)).';
    gen_vecs=cell(1,rank_max/2+1);

    % Compute the linear term and rotational derivatives
    for ten_rank=pot_ranks

        % Get the rotation generators of the potential rank
        spin_ops=pauli(2*ten_rank+1);
        rot_gens={spin_ops.x,spin_ops.y,spin_ops.z};

        % Assemble the coefficient vector with K descending and the (L,-K) partners included
        coef_vec=zeros(2*ten_rank+1,1,'like',pot_list);
        for k=find(pot_list(:,1)==ten_rank).'
            coef_vec(ten_rank+1-pot_list(k,2))=pot_list(k,3);
            coef_vec(ten_rank+1+pot_list(k,2))=pot_list(k,3);
        end

        % Apply the rotation generators to the potential
        gen_vecs{ten_rank/2+1}=[rot_gens{1}*coef_vec rot_gens{2}*coef_vec rot_gens{3}*coef_vec];

        % Add the part linear in the potential
        for j=1:3
            for k=1:3
                xlk{ten_rank/2+1}=xlk{ten_rank/2+1}-0.5*dten(j,k)*(rot_gens{j}*(rot_gens{k}*coef_vec));
            end
        end

    end

    % Add the part quadratic in the potential for K>=0
    for rank_1=pot_ranks

        % Loop over the second potential rank
        for rank_2=pot_ranks

            % Contract the generator images with the diffusion tensor
            prod_mat=zeros(2*rank_1+1,2*rank_2+1);
            for j=1:3
                for k=1:3
                    prod_mat=prod_mat+dten(j,k)*(gen_vecs{rank_1/2+1}(:,j)*gen_vecs{rank_2/2+1}(:,k).');
                end
            end

            % Couple the potential terms into every rank allowed by the triangle rule
            for rank_3=abs(rank_1-rank_2):2:(rank_1+rank_2)
                for proj_1=-rank_1:rank_1
                    for proj_2=-rank_2:rank_2
                        proj_3=proj_1+proj_2;
                        if (proj_3>=0)&&(proj_3<=rank_3)
                            xlk{rank_3/2+1}(rank_3+1-proj_3)=xlk{rank_3/2+1}(rank_3+1-proj_3)-...
                                0.25*(2*rank_3+1)*(-1)^proj_3*...
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1,rank_max+1)*...
                                w3j(rank_1/2+1,rank_2/2+1,rank_3/2+1,rank_max+1-proj_1,rank_max+1-proj_2)*...
                                prod_mat(rank_1+1-proj_1,rank_2+1-proj_2);
                        end
                    end
                end
            end

        end

    end

    % Get the K<0 coefficients from the K>=0 ones using the reality condition
    for n=1:numel(xlk)
        for k=1:(4*(n-1))/2
            xlk{n}(2*(n-1)+1+k)=((-1)^k)*conj(xlk{n}(2*(n-1)+1-k));
        end
    end

    % Publish only a complete cache record
    write_record(cache_file,'xlk',xlk);

end

end

% Treat an unreadable optional cache as a miss
function data=read_record(file,name)
data=[];
if isfile(file)
    try
        record=load(file,name);
        data=record.(name);
    catch
        warning('unreadable SLE cache record: %s',file);
    end
end
end

% Keep incomplete records out of concurrent calculations
function write_record(file,name,data)
temp_file=[tempname(fileparts(file)) '.mat'];
try
    record.(name)=data;
    save(temp_file,'-struct','record','-v7.3');
    movefile(temp_file,file,'f');
catch
    if isfile(temp_file), delete(temp_file); end
    warning('unable to store SLE cache record: %s',file);
end
end

% Consistency enforcement
function grumble(pot_order,pot_rank,pot_proj,pot_coef,tau_c)
if (~isnumeric(pot_order))||(~isreal(pot_order))||(~isscalar(pot_order))||...
   (pot_order<4)||(mod(pot_order,4)~=0)
    error('pot_order must be a real positive integer divisible by four.');
end
if (~isnumeric(pot_rank))||(~isreal(pot_rank))||isempty(pot_rank)||(~isrow(pot_rank))||...
   any(mod(pot_rank,2)~=0)||any(pot_rank<2)
    error('pot_rank must be a row vector of even integers not smaller than 2.');
end
if 2*max(pot_rank)~=pot_order
    error('pot_order must be equal to twice the largest element of pot_rank.');
end
if (~isnumeric(pot_proj))||(~isreal(pot_proj))||(~isrow(pot_proj))||...
   (numel(pot_proj)~=numel(pot_rank))||any(mod(pot_proj,2)~=0)||...
   any(pot_proj<0)||any(pot_proj>pot_rank)
    error('pot_proj must be a row vector of even integers, one per potential term, with 0<=K<=L.');
end
if (~isnumeric(pot_coef))||(~isreal(pot_coef))||(~isrow(pot_coef))||...
   (numel(pot_coef)~=numel(pot_rank))||(~all(isfinite(pot_coef)))
    error('pot_coef must be a row vector of finite real numbers, one per potential term.');
end
pairs=zeros(numel(pot_rank),2);
pairs(:,1)=pot_rank;
pairs(:,2)=pot_proj;
if size(unique(pairs,'rows'),1)~=numel(pot_rank)
    error('each combination of L and K can only appear once in the potential.');
end
if (~isnumeric(tau_c))||(~isreal(tau_c))||...
   (~isscalar(tau_c)&&~isequal(size(tau_c),[3 3]))||any(~isfinite(tau_c),'all')
    error('tau_c must be a real scalar or a real 3x3 matrix.');
end
if isscalar(tau_c)&&(tau_c<=0)
    error('tau_c must be positive.');
end
if (numel(tau_c)==9)&&((norm(tau_c-tau_c','fro')>1e-12*norm(tau_c,'fro'))||...
                       any(eig((tau_c+tau_c')/2)<=0))
    error('3x3 tau_c must be symmetric positive definite.');
end
end

% The first principle is that you must not fool yourself - and you
% are the easiest person to fool.
%
% Richard P. Feynman

