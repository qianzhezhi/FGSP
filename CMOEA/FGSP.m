function res=FGSP(mop,popSize,T_parameter,group)
%%初始化过程
    nt = T_parameter(group,1);
    taot = T_parameter(group,2);
    iteration=T_parameter(group,3);
    cnt = 1/nt;
    paramIn = {'popsize', popSize, 'niche', 5, 'iteration', iteration, 'method', 'te','nt',nt,'taot',taot};
    lower=mop.domain(:,1);
    upper=mop.domain(:,2);
    %global variable definition.
    global params idealpoint objDim parDim;
    
    gen=0;%进化的代数
    current_time = 0;
    T=1;
    T0 =60;
    [objDim, parDim, idealpoint, params, subproblems]=init(mop, gen, paramIn);
    
        
    while ~terminate(gen)

      if gen < T0
          t = 0;
      else
          t = cnt*(floor((gen-T0)/taot)+1); 
      end
       
%%动态处理过程         
        if t~= current_time

             pareto = [subproblems.feasiblepoint]; 
             POF=[];POS=[];
             for i=1:size(pareto,2)
                 if ~isempty(pareto(i).objective)
                    POF=[POF;pareto(i).objective];
                    POS=[POS;pareto(i).parameter];
                 end
             end

             [ranks,~,~] = fastNonDominatedSort(POF);
              POF_total = POF(ranks == 1,:);
              POS_total = POS(ranks == 1,:);
              if size(POF_total,1)>popSize
                 crowdedDist = calculateCrowdingDistance(POF_total, ones(size(POF_total,1),1));
                   [~,idx] = sort(crowdedDist, 'descend');
                   selectedSols = idx(1:params.popsize);
                   res{T}.POS_iter=POS_total(selectedSols,:);
                   res{T}.POF_iter=POF_total(selectedSols,:);
              else
                 res{T}.POS_iter=POS_total;
                 res{T}.POF_iter=POF_total;
              end
             res{T}.turePOF = getBenchmarkPOF(mop.Name,group,T,T_parameter);
             T=T+1;

%%FIGP
             if T<3
                newpop = initialize_variables(params.popsize, mop.pd,lower,upper);
			 else
			
			 POS_t1=res{T-1}.POS_iter;
			 POS_t2=res{T-2}.POS_iter;
             POF_t1=res{T-1}.POF_iter;
			 POF_t2=res{T-2}.POF_iter;
			 newpop = DIP_prediction(POS_t1,POF_t1, POS_t2, POF_t2,mop);
             newpop=newpop';
             left = params.popsize-size(newpop,1);
             Len = min(left, size(POS_t1,1));
             for i=1:Len
               newpop = [newpop; POS_t1(i,:)]; 
             end
              mini=min(size(POS_t1,1),params.popsize-size(newpop,1));
              tempop = addGaussianNoise_2(POS_t1', mini, mop.pd, mop);
              newpop=[newpop;tempop'];
              if size(newpop,1)<0.8*params.popsize
                 mini=min(0.8*params.popsize-size(newpop,1),size(newpop,1));
                 tempop = addGaussianNoise_2(newpop', mini, mop.pd, mop);
                 newpop=[newpop;tempop'];
              end  
             if (params.popsize-size(newpop,1))>0
                 tempop=initialize_variables(params.popsize-size(newpop), mop.pd,lower,upper);
                 newpop=[newpop;tempop];
             end
             end
              newpop=newpop(1:popSize,:);
             [objDim, parDim, idealpoint, params, subproblems]=init(mop, gen, paramIn, newpop);
             current_time = t;
        end
        if t==0
            time=gen;
            maxgen=T0;
        else
            time=gen-T0-params.taot*(T-2);
            maxgen=params.taot;
        end
        subproblems = FGES(gen, subproblems, mop, params, time, maxgen,T);
       
        
         fprintf('iteration %u finished.\n', gen);
         gen = gen+1;

      
    end  


end

