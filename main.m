clc
clear
n = 8;
realizations = graph_realizations(n);
[Xv,Zv] = tensor(n);
fixedAB = [2,1];
initialAB = [2,1];
eta = 1;
psi_0 = (1/sqrt(2))^n*ones(2^n,1);
delta_t0 = 0.01;
p0 = 200;
ParaEvolve0 = betagamma(p0,delta_t0);

choice = input('select the function (1:overlap; 2: M2, \Delta E and F; 3:energy level and gap;4: M3, \Delta E and F;5: M1, \Delta E and F)');
switch choice
    case 1
        edges = xlsread(strcat(strcat('qubit=',mat2str(n)),'.xlsx'),mat2str(0));
        delta_t = 0.01;
        ta = 5;
        p=ta/delta_t;
        Result_t = zeros(1,p+1);
        ParaEvolve = betagamma(p,delta_t);
        [~,~,optAB,~] = optimization(initialAB,eta,psi_0,edges,ParaEvolve0,fixedAB,Xv,Zv);
        optAB = optAB(end,:);
        [opt_psif] = QAA_evolve(psi_0,edges,ParaEvolve,optAB,Xv,Zv);
        [fix_psif] = QAA_evolve(psi_0,edges,ParaEvolve,fixedAB,Xv,Zv);
        [H_C_fix,~,k] = costH(edges,fixedAB,Zv);
        [H_C_opt,~,~] = costH(edges,optAB,Zv);
        kd = 1;
        Result_opt_p = zeros(k+kd,p+1);
        Result_fix_p = zeros(k+kd,p+1);
        for sj = 0:1:p
            tj = sj*delta_t;        
            Ht_opt = tolH(H_C_opt,n,Xv,tj,ta);
            Ht_fix = tolH(H_C_fix,n,Xv,tj,ta);
            [Result_opt_p(:,sj+1)] = QAA_overlap(Ht_opt,opt_psif(:,sj+1),k,kd);
            [Result_fix_p(:,sj+1)] = QAA_overlap(Ht_fix,fix_psif(:,sj+1),k,kd);
            Result_t(sj+1) = tj;
        end       
        num_colors = k+kd;
        golden_ratio = 0.618033988749895;
        h = mod((0:num_colors-1)' * golden_ratio, 1);
        colors = hsv2rgb([h, 0.8*ones(num_colors, 1), 0.9*ones(num_colors, 1)]);
        figure
        hold on
        for i = 1:(k+kd)
            plot(Result_t(1:end-1), Result_opt_p(i,1:end-1), '-', 'Color', colors(i,:), 'LineWidth', 2);
        end
        xlabel('t_a')
        ylabel('overlap')
        legend(arrayfun(@(x) sprintf('E_%d', x-1), 1:(k+kd), 'UniformOutput', false), ...
            'Location','southwest') 
        box on
        figure
        hold on
        for i = 1:(k+kd)
            plot(Result_t(1:end-1),Result_fix_p(i,1:end-1), '-', 'Color', colors(i,:),'LineWidth', 2);
        end
        xlabel('t_a')
        ylabel('overlap')
        legend(arrayfun(@(x) sprintf('E_%d', x-1), 1:(k+kd), 'UniformOutput', false), ...
            'Location','southwest')
        box on

    case 2
        ta_min = 0;
        step_ta = 2.5;
        ta_max = 30;
        Lstep = round((ta_max-ta_min)/step_ta);
        Result_energy_opt = zeros(realizations,Lstep+1);
        Result_fidelity_opt = zeros(realizations,Lstep+1);
        Result_energy_fix = zeros(realizations,Lstep+1);
        Result_fidelity_fix = zeros(realizations,Lstep+1);
        Result_P_opt = zeros(1,realizations);
        Result_P_fix = zeros(1,realizations);
        Result_p_opt_tol = zeros(realizations,Lstep+1);
        Result_p_fix_tol = zeros(realizations,Lstep+1);
        Result_ta = zeros(1,Lstep+1);
        iteration = zeros(1,realizations);
        for rj=1:1:realizations
            edges = xlsread(strcat(strcat('qubit=',mat2str(n)),'.xlsx'),mat2str(rj-1));
            [E,F,optAB,iteration(rj)] = optimization(initialAB,eta,psi_0,edges,ParaEvolve0,fixedAB,Xv,Zv);
            Result_P_opt(rj) = prod(1-F,'all');
            [F_fix,~] = objective(psi_0,edges,ParaEvolve0,fixedAB,fixedAB,Xv,Zv);
            Result_P_fix(rj) = (1-F_fix)^(3*iteration(rj));
            optAB = optAB(end,:);
            [Result_fidelity_opt(rj,1),Result_energy_opt(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,optAB,Xv,Zv);
            [Result_fidelity_fix(rj,1),Result_energy_fix(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,fixedAB,Xv,Zv);
            Result_p_opt_tol(rj,1) = (1-Result_fidelity_opt(rj,1))*Result_P_opt(rj);
            Result_p_fix_tol(rj,1) = (1-Result_fidelity_fix(rj,1))*Result_P_fix(rj);
            Result_ta(1) = p0*delta_t0;
            for sj = 1:1:Lstep
                taj = ta_min+sj*step_ta;
                Result_ta(sj+1) = taj;
                delta_tj = delta_t0;
                pj = taj/delta_t0;
                ParaEvolvej = betagamma(pj,delta_tj);
                [Result_fidelity_opt(rj,sj+1),Result_energy_opt(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,optAB,Xv,Zv);
                [Result_fidelity_fix(rj,sj+1),Result_energy_fix(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,fixedAB,Xv,Zv);
                Result_p_opt_tol(rj,sj+1) = (1-Result_fidelity_opt(rj,sj+1))*Result_P_opt(rj);
                Result_p_fix_tol(rj,sj+1) = (1-Result_fidelity_fix(rj,sj+1))*Result_P_fix(rj);
            end
        end
        Mean_energy_opt = mean(Result_energy_opt,1);
        Mean_energy_fix = mean(Result_energy_fix,1);
        Mean_fidelity_opt = mean(Result_fidelity_opt,1);
        Mean_fidelity_fix = mean(Result_fidelity_fix,1);
        Mean_p_opt_tol = mean(Result_p_opt_tol,1);
        Mean_p_fix_tol = mean(Result_p_fix_tol,1);
        Stds_energy_opt = std(Result_energy_opt)/sqrt(realizations);
        Stds_energy_fix = std(Result_energy_fix)/sqrt(realizations);
        Stds_fidelity_opt = std(Result_fidelity_opt)/sqrt(realizations);
        Stds_fidelity_fix = std(Result_fidelity_fix)/sqrt(realizations);
        Stds_p_opt_tol = std(Result_p_opt_tol)/sqrt(realizations);
        Stds_p_fix_tol = std(Result_p_fix_tol)/sqrt(realizations);
        figure
        errorbar(Result_ta,Mean_energy_opt,Stds_energy_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_energy_fix,Stds_energy_fix,'--','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('\Delta E')
        legend('our method','original method','Location','northeast')
        figure
        errorbar(Result_ta,Mean_fidelity_opt,Stds_fidelity_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_fidelity_fix,Stds_fidelity_fix,':','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('F')
        legend('our method','original method','Location','southeast')
        figure
        errorbar(Result_ta,Mean_p_opt_tol,Stds_p_opt_tol,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_p_fix_tol,Stds_p_fix_tol,'--','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('failure probability')
        legend('our method','original method','Location','northeast')

    case 3
        ta_min = 0;
        step_ta = 0.01;
        ta_max = 2;
        edges = xlsread(strcat(strcat('qubit=',mat2str(n)),'.xlsx'),mat2str(0));
        [H_C_fix,~,de] = costH(edges,fixedAB,Zv);
        Lstep = round((ta_max-ta_min)/step_ta);
        Result_t = zeros(1,Lstep+1);
        Result_Eopt = zeros(de+1,Lstep+1);
        Result_Efix = zeros(de+1,Lstep+1);
        Result_t(1) = ta_min;
        optAB = [5.107904315133965,3.689557292517193];
        [H_C_opt,~,~] = costH(edges,optAB,Zv);
        Ht_opt_0 = tolH(H_C_opt,n,Xv,0,ta_max);
        Ht_fix_0 = tolH(H_C_fix,n,Xv,0,ta_max);
        [psiopt0,Dopt0] = eig(Ht_opt_0);
        [psifix0,Dfix0] = eig(Ht_fix_0);
        Dopt0 = diag(Dopt0);
        Dfix0 = diag(Dfix0);
        dd = 5;
        for i = 1:1:de+dd
            Result_Eopt(i,1) = Dopt0(i);
            Result_Efix(i,1) = Dfix0(i);
        end
        for sj = 1:1:Lstep
            tj = ta_min+sj*step_ta;
            Ht_opt_t = tolH(H_C_opt,n,Xv,tj,ta_max);
            Ht_fix_t = tolH(H_C_fix,n,Xv,tj,ta_max);
            [psiopt,Dopt] = eig(Ht_opt_t);
            [psifix,Dfix] = eig(Ht_fix_t);
            Dopt = diag(Dopt);
            Dfix = diag(Dfix);
            for i = 1:1:de+dd
                Result_Eopt(i,sj+1) = Dopt(i);
                Result_Efix(i,sj+1) = Dfix(i);
            end
            Result_t(sj+1) = tj;
        end
        figure
        popt = (Result_Eopt(de+1,:)-Result_Eopt(1,:));
        pfix = (Result_Efix(de+1,:)-Result_Efix(1,:));
        Result_t = Result_t/ta_max;
        plot(Result_t,popt,'-','Color',[1,0.6,0.07],'LineWidth',2)
        hold on
        plot(Result_t,pfix,'--','Color',[0.2,0.63,0.79],'LineWidth',2)
        xlim([0 1])
        legend('method 1','original method','Location','northeast')
        xlabel('t/t_a')
        ylabel('\delta E')
        num_colors = de+1;
        golden_ratio = 0.618033988749895;
        h = mod((0:num_colors-1)' * golden_ratio, 1);
        colors = hsv2rgb([h, 0.8*ones(num_colors, 1), 0.9*ones(num_colors, 1)]);
        figure
        hold on
        for i = 1:(de+1)
            plot(Result_t, Result_Efix(i,:), '-', 'Color', colors(i,:), 'LineWidth', 2);
        end
        box on
        xlabel('t/t_a')
        ylabel('energy level')
        legend(arrayfun(@(x) sprintf('E_%d', x-1), 1:(de+1), 'UniformOutput', false), ...
            'Location','northwest')
    case 4
        ta_min = 0;
        step_ta = 2.5;
        ta_max = 30;
        Lstep = round((ta_max-ta_min)/step_ta);
        Result_energy_opt = zeros(realizations,Lstep+1);
        Result_fidelity_opt = zeros(realizations,Lstep+1);
        Result_energy_fix = zeros(realizations,Lstep+1);
        Result_fidelity_fix = zeros(realizations,Lstep+1);
        Result_ta = zeros(1,Lstep+1);
        n0 = 8;
        realizations0 = graph_realizations(n0);
        Result_optAB = zeros(realizations0,2);
        [Xv_n0,Zv_n0] = tensor(n0);
        psi_0_n0 = (1/sqrt(2))^n0*ones(2^n0,1);
        for rj0=1:1:realizations0
            edges0 = xlsread(strcat(strcat('qubit=',mat2str(n0)),'.xlsx'),mat2str(rj0-1));
            [~,~,optAB,~] = optimization(initialAB,eta,psi_0_n0,edges0,ParaEvolve0,fixedAB,Xv_n0,Zv_n0);
            optAB = optAB(end,:);
            Result_optAB(rj0,1) = optAB(1);
            Result_optAB(rj0,2) = optAB(2);
        end
        optAB_ave = mean(Result_optAB,1);
        for rj=1:1:realizations
            edges = xlsread(strcat(strcat('qubit=',mat2str(n)),'.xlsx'),mat2str(rj-1));
            [Result_fidelity_opt(rj,1),Result_energy_opt(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,optAB_ave,Xv,Zv);
            [Result_fidelity_fix(rj,1),Result_energy_fix(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,fixedAB,Xv,Zv);
            for sj = 1:1:Lstep
                taj = ta_min+sj*step_ta;
                Result_ta(sj+1) = taj;
                pj = taj/delta_t0;
                ParaEvolvej = betagamma(pj,delta_t0);
                [Result_fidelity_opt(rj,sj+1),Result_energy_opt(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,optAB_ave,Xv,Zv);
                [Result_fidelity_fix(rj,sj+1),Result_energy_fix(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,fixedAB,Xv,Zv);
            end
        end
        Mean_energy_opt = mean(Result_energy_opt,1);
        Mean_energy_fix = mean(Result_energy_fix,1);
        Mean_fidelity_opt = mean(Result_fidelity_opt,1);
        Mean_fidelity_fix = mean(Result_fidelity_fix,1);
        Stds_energy_opt = std(Result_energy_opt)/sqrt(realizations);
        Stds_energy_fix = std(Result_energy_fix)/sqrt(realizations);
        Stds_fidelity_opt = std(Result_fidelity_opt)/sqrt(realizations);
        Stds_fidelity_fix = std(Result_fidelity_fix)/sqrt(realizations);
        figure
        errorbar(Result_ta,Mean_energy_opt,Stds_energy_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_energy_fix,Stds_energy_fix,'--','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('\Delta E')
        legend('our method','original method','Location','northeast')
        figure
        errorbar(Result_ta,Mean_fidelity_opt,Stds_fidelity_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_fidelity_fix,Stds_fidelity_fix,':','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('F')
        legend('our method','original method','Location','southeast')

    case 5
        ta_min = 0;
        step_ta = 2.5;
        ta_max = 30;
        Lstep = round((ta_max-ta_min)/step_ta);
        Result_energy_opt = zeros(realizations,Lstep+1);
        Result_fidelity_opt = zeros(realizations,Lstep+1);
        Result_energy_fix = zeros(realizations,Lstep+1);
        Result_fidelity_fix = zeros(realizations,Lstep+1);
        Result_P_opt = zeros(Lstep+1,realizations);
        Result_P_fix = zeros(Lstep+1,realizations);
        Result_p_opt_tol = zeros(realizations,Lstep+1);
        Result_p_fix_tol = zeros(realizations,Lstep+1);
        iteration = zeros(Lstep+1,realizations);
        Result_ta = zeros(1,Lstep+1);
        for rj=1:1:realizations
            edges = xlsread(strcat(strcat('qubit=',mat2str(n)),'.xlsx'),mat2str(rj-1));
            [~,F,optAB,iteration(1,rj)] = optimization(initialAB,eta,psi_0,edges,ParaEvolve0,fixedAB,Xv,Zv);
            Result_P_opt(1,rj) = prod(1-F,'all');
            [F_fix,~] = objective(psi_0,edges,ParaEvolve0,fixedAB,fixedAB,Xv,Zv);
            Result_P_fix(1,rj) = (1-F_fix)^(3*iteration(1,rj));
            optAB = optAB(end,:);
            [Result_fidelity_opt(rj,1),Result_energy_opt(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,optAB,Xv,Zv);
            [Result_fidelity_fix(rj,1),Result_energy_fix(rj,1)] = objective(psi_0,edges,ParaEvolve0,fixedAB,fixedAB,Xv,Zv);
            Result_ta(1) = p0*delta_t0;
            Result_p_opt_tol(rj,1) = (1-Result_fidelity_opt(rj,1))*Result_P_opt(1,rj);
            Result_p_fix_tol(rj,1) = (1-Result_fidelity_fix(rj,1))*Result_P_fix(1,rj);
            for sj = 1:1:Lstep
                taj = ta_min+sj*step_ta;
                Result_ta(sj+1) = taj;
                delta_tj = delta_t0;
                pj = taj/delta_t0;
                ParaEvolvej = betagamma(pj,delta_tj);
                [~,F,optAB,iteration(sj+1,rj)] = optimization(initialAB,eta,psi_0,edges,ParaEvolvej,fixedAB,Xv,Zv);
                Result_P_opt(sj+1,rj) = prod(1-F,'all');
                [F_fixj,~] = objective(psi_0,edges,ParaEvolvej,fixedAB,fixedAB,Xv,Zv);
                Result_P_fix(sj+1,rj) = (1-F_fixj)^(3*iteration(sj+1,rj));
                optAB = optAB(end,:);
                [Result_fidelity_opt(rj,sj+1),Result_energy_opt(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,optAB,Xv,Zv);
                [Result_fidelity_fix(rj,sj+1),Result_energy_fix(rj,sj+1)] = objective(psi_0,edges,ParaEvolvej,fixedAB,fixedAB,Xv,Zv);                
                Result_p_opt_tol(rj,sj+1) = (1-Result_fidelity_opt(rj,sj+1))*Result_P_opt(sj+1,rj);
                Result_p_fix_tol(rj,sj+1) = (1-Result_fidelity_fix(rj,sj+1))*Result_P_fix(sj+1,rj);
            end
        end
        Mean_energy_opt = mean(Result_energy_opt,1);
        Mean_energy_fix = mean(Result_energy_fix,1);
        Mean_fidelity_opt = mean(Result_fidelity_opt,1);
        Mean_fidelity_fix = mean(Result_fidelity_fix,1);
        Mean_p_opt_tol = mean(Result_p_opt_tol,1);
        Mean_p_fix_tol = mean(Result_p_fix_tol,1);
        Stds_energy_opt = std(Result_energy_opt)/sqrt(realizations);
        Stds_energy_fix = std(Result_energy_fix)/sqrt(realizations);
        Stds_fidelity_opt = std(Result_fidelity_opt)/sqrt(realizations);
        Stds_fidelity_fix = std(Result_fidelity_fix)/sqrt(realizations);
        Stds_p_opt_tol = std(Result_p_opt_tol)/sqrt(realizations);
        Stds_p_fix_tol = std(Result_p_fix_tol)/sqrt(realizations);
        figure
        errorbar(Result_ta,Mean_energy_opt,Stds_energy_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_energy_fix,Stds_energy_fix,'--','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('\Delta E')
        legend('our method','original method','Location','northeast')
        figure
        errorbar(Result_ta,Mean_fidelity_opt,Stds_fidelity_opt,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_fidelity_fix,Stds_fidelity_fix,':','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        xlabel('t_a')
        ylabel('F')
        legend('our method','original method','Location','southeast')
        figure
        errorbar(Result_ta,Mean_p_opt_tol,Stds_p_opt_tol,'-','Color',[1,0.6,0.07],'LineWidth',2,'MarkerSize',3)
        hold on
        errorbar(Result_ta,Mean_p_fix_tol,Stds_p_fix_tol,'--','Color',[0.2,0.63,0.79],'LineWidth',2,'MarkerSize',3)
        set(gca, 'YScale', 'log');
        xlabel('t_a')
        ylabel('failure probability')
        legend('our method','original method','Location','northeast')
end



