function [ind,PP] = genetic_op_two(subproblems, index, domain, params)
%GENETIC_OP_TWO 此处显示有关此函数的摘要
global idealpoint;

%选两个随机解
    si = ones(1,2)*index;
    delta = 0.1;
    if rand < delta
        neighbourindex = subproblems(index).neighbour; 
        %The random draw from the neighbours.
        nsize = length(neighbourindex);
        PP = randperm(nsize);
        si(1)=neighbourindex(PP(1));       
        si(2)=neighbourindex(PP(2));    
    else
        N=params.popsize;
        PP = randperm(N);
        si(1)=PP(1);
        si(2)=PP(2);
    end
    selectpoints=[];
    for i=1:size(si,2)
            if numel(subproblems(si(i)).feasiblepoint)>0
               [~, min_idx] = min(subobjective(repmat([subproblems(si(1,i)).weight], 1, size(vertcat(subproblems(si(1,i)).feasiblepoint.objective),1)), vertcat(subproblems(si(1,i)).feasiblepoint.objective),  idealpoint, params.dmethod));

                selectpoints =[selectpoints;subproblems(si(1,i)).feasiblepoint(min_idx).parameter];
            else
                 selectpoints =[selectpoints;subproblems(si(1,i)).curpoint.parameter];
            end
    end 

   
    [~, min_idx] = min(subobjective(repmat([subproblems(index).weight], 1, size(vertcat(subproblems(index).feasiblepoint.objective),1)), vertcat(subproblems(index).feasiblepoint.objective),  idealpoint, params.dmethod));
    pop_win=subproblems(index).feasiblepoint(min_idx);
    pop_lose=subproblems(index).curpoint;
    newpoint = pop_lose.parameter+rand*(pop_win.parameter-pop_lose.parameter)+rand*(selectpoints(1,:)-selectpoints(2,:));
    
% end
%repair the new value.
    newpoint=max(newpoint, domain(:,1)');
    newpoint=min(newpoint, domain(:,2)');
    ind = struct('parameter',newpoint,'objective',[], 'constrain',[]);
    ind = polynomial_mutate(ind, domain(:,1)', domain(:,2)');



