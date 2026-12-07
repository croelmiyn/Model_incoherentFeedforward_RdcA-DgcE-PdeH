%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Code for the model of incoherent feedward loop in Chen et al, Cell     
% Reports (2026)                                                      
% Date: 2026/10/27 
% Author: Remy Colin, MPI for Terrrestrial Microbiology, Marburg, Germany
% Purpose: Reproduce the indicated figures in the Manuscript
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% global variable

ae = @(a,e,K) ((a+e+K)-sqrt((a+e+K).^2-4.*a.*e))/2;

%% Fig. 1F
i = 10.^(-4:0.1:1)';
e = 0.03;
K = 0.001;%10.^(-1:0.2:1);


a = i./(1+i);
h = i./(1+i);

pde0 = 0.015;
dgc0 = 0.01;

pdeCst = 0.06;
dgcCst = 0.01;


dgc = (dgc0+ ae(a,e,K))./(pde0+h);
dgc_aCst = (dgcCst)./(pde0+h);
dgc_hCst = (dgc0 + ae(a,e,K))./(pdeCst);


figure
semilogx(i,dgc)
hold on
semilogx(i,dgc_aCst)
semilogx(i,dgc_hCst)
title(['dgcE = ',num2str(e),' K=',num2str(K),' Pde0 = ',num2str(pde0),' Dgc0=',num2str(dgc0)])
legend('rdcA, pdeH ind.',['pdeH ind., dgc = ',num2str(dgcCst)],['rdcA ind., pde = ',num2str(pdeCst)])
ylabel('[c-di-GMP]')
xlabel('Inducer concentration')
set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.1],'PlotboxAspectRatio',[1.2 1 1],'Fontsize',14,'TickLength',[0.02 0.05])


%% Supplementary Figure 1H
% vary DgcE and K for rdcA and pdeH both induced, otherPDE/DGC=0
i = 10.^(-4:0.1:2)';
%e = [0.01,0.03,0.1,0.3,1];
e = [0.001,0.01,0.1,1]; % for plot SI
K = [0,10^-4,10^-3,10^-2,10^-1,1];%10.^(-1:0.2:1);

a = i./(1+i);
h = i./(1+i);

other_pdes= 0.0;
other_dgcs= 0.0;

out_1H = i;

figure
for j= 1:length(e)
    subplot(1,length(e),j)
    dgc = (other_dgcs+ ae(a,e(j),K))./(other_pdes+h);
    semilogx(i,dgc)
    title(['dgcE = ',num2str(e(j))])
    legend(num2str(K'))
    ylabel('[cdGMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)
    out_1H = [out_1H,dgc];
end

%% Supplementary figure 1I
% Baseline activity variation
% only rdca pdeH induced

ae = @(a,e,K) ((a+e+K)-sqrt((a+e+K).^2-4.*a.*e))/2;

i = 10.^(-4:0.1:1)';
e = 0.03;
K = 0.001;%10.^(-1:0.2:1);

a = i./(1+i);
h = i./(1+i);

pde0 = [0.001,0.01,0.03,0.1];
ratio = [0.3,0.7,1,1.5];

out_1I = i;

figure
for j= 1:length(pde0)
    subplot(1,length(pde0),j)
    
    dgc0 = ratio.*pde0(j);

    dgc = (dgc0+ ae(a,e,K))./(pde0(j)+h);
    
    semilogx(i,dgc)
    title([' Pde0 = ',num2str(pde0(j))])
    legend(num2str(ratio'))
    ylabel('[c-di-GMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.5],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)
    out_1I = [out_1I,dgc];
end

%% Supplementary figure 1J (panel 1-2)
% vary PDE/DGC expression in WT at 7h 

ae = @(a,e,K) ((a+e+K)-sqrt((a+e+K).^2-4.*a.*e))/2;

i = 10.^(-4:0.1:1)';
e = 0.03;
K = 0.001;%10.^(-1:0.2:1);

a = i./(1+i);
h = i./(1+i);

pde0 = 0.015;
dgc0 = 0.01;%0.7*pde0;

pdeCst = [0.03,0.06,0.1];
dgcCst = [0.003,0.01,0.02];

dgc = (dgc0+ ae(a,e,K))./(pde0+h);
dgc_aCst = (dgcCst)./(pde0+h);
dgc_hCst = (dgc0 + ae(a,e,K))./(pdeCst);

out_1J = i;

figure

    subplot(1,2,1)
    semilogx(i,dgc)
    hold on
    semilogx(i,dgc_aCst)
    title([' Pde0 = ',num2str(pde0),' Dgc0=',num2str(dgc0),' pdeH ind only'])
    legend(['rdcA, pdeH ind.';cellstr(num2str(dgcCst'))])
    ylabel('[c-di-GMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.5],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)

    subplot(1,2,2)
    semilogx(i,dgc)
    hold on
    semilogx(i,dgc_hCst)
    title([' Pde0 = ',num2str(pde0),' Dgc0=',num2str(dgc0),' rdcA ind only'])
    legend(['rdcA, pdeH ind.';cellstr(num2str(pdeCst'))])
    ylabel('[c-di-GMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.5],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)
    
    out_1J = [out_1J,dgc_aCst,dgc_hCst,dgc];
%% Supplementary figure 1J (panel 3-4)
% vary PDE/DGC expression in WT at 7h 

ae = @(a,e,K) ((a+e+K)-sqrt((a+e+K).^2-4.*a.*e))/2;

i = 10.^(-4:0.1:1)';
e = 0.03;
K = 0.001;%10.^(-1:0.2:1);

a = i./(1+i);
h = i./(1+i);

pde0 = 0.0;
dgc0 = 0.0;%0.7*pde0;

pdeCst = [0.03,0.06,0.1];
dgcCst = [0.003,0.01,0.02];

dgc = (dgc0+ ae(a,e,K))./(pde0+h);
dgc_aCst = (dgcCst)./(pde0+h);
dgc_hCst = (dgc0 + ae(a,e,K))./(pdeCst);


figure

    subplot(1,2,1)
    semilogx(i,dgc)
    hold on
    semilogx(i,dgc_aCst)
    title([' Pde0 = ',num2str(pde0),' Dgc0=',num2str(dgc0),' pdeH ind only'])
    legend(['rdcA, pdeH ind.';cellstr(num2str(dgcCst'))])
    ylabel('[c-di-GMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.5],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)

    subplot(1,2,2)
    semilogx(i,dgc)
    hold on
    semilogx(i,dgc_hCst)
    title([' Pde0 = ',num2str(pde0),' Dgc0=',num2str(dgc0),' rdcA ind only'])
    legend(['rdcA, pdeH ind.';cellstr(num2str(pdeCst'))])
    ylabel('[c-di-GMP]')
    xlabel('Inducer concentration')
    set(gca,'XLim',[min(i) max(i)],'YLim',[0 1.5],'PlotboxAspectRatio',[1 1 1],'Fontsize',14)

    out_1J = [out_1J,dgc_aCst,dgc_hCst,dgc];
