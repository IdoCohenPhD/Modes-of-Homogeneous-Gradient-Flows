close all;
clear all;
clc;


%% load data and define path
addpath('./pLaplace');
p = 1.01;

%% initial flow and elemntary characterizations
f = imread('./zebra_media_gmu.jpg');
f = double(rgb2gray(f));
f = imresize(f,0.16);
disp(['length of f ',num2str(length(f(:)))]);
f = f - mean(f(:));                     %zero mean signal
f = double(f)/double(max(f(:)));

[row,col] = size(f);                    %size of the signal
h=figure(29);imshow(f,[])                 %showing the signal f for the article
h.InnerPosition(3)=col;                 %adjust the window to the image
h.InnerPosition(4)=row;    %adjust the window to the image
ha = gca;set(ha,'position',[0 0 1 1]);  %adjust the window to the image [left bottom width height]
h = gcf;set(h,'color','w');             %something with the frame maybe...
drawnow;                                %draw now
% write_pdf_New_Image('fullZebra',h,h.InnerPosition(3),h.InnerPosition(4))



[row,col] = size(f);                    %size of the signal
h=figure(30);imshow(f,[])                 %showing the signal f for the article
h.InnerPosition(3)=col;                 %adjust the window to the image
h.InnerPosition(4)=row;    %adjust the window to the image
ha = gca;set(ha,'position',[0 0 1 1]);  %adjust the window to the image [left bottom width height]
h = gcf;set(h,'color','w');             %something with the frame maybe...
drawnow;                                %draw now
% write_pdf_New_Image('fullNoiseZebra',h,h.InnerPosition(3),h.InnerPosition(4))


u = f;
%     checkOut = zeros(size(f));
numItr = 2^10;
tic
%% p-flow
dataMatCrea = 1;
Tvec = 0;
if(dataMatCrea>0)
    uT = zeros(length(f(:)),numItr);
%     dtT = zeros(1,numItr);
    tic
    for iii=1:1:numItr
        uT(:,iii)=u(:);
        ut = lapi(u,p);
%         dt = -delta*((ut(:)'*u(:)))/(norm(ut(:))^2);
        dt = 0.001;%+0.0001*iii/numItr;
        u = u+ut*dt;
        diff = u(:)-uT(:,iii);
        Tvec = [Tvec,-((norm(ut(:))^2)/(ut(:)'*uT(:,iii)))*dt];

%         Tvec = [Tvec,-dt*(norm(ut(:))^2)/(ut(:)'*u(:))];
%         u = u+ut*dt;
        if(mod(iii,floor(numItr/10))==0)
            figure(26);imagesc(u);colorbar;
        end
    end
    toc
end

%%
% clear all;
% load('donkyAnalysis.mat')
for iii = 1:1:length(u(:))
    [uT(iii,:),tre] = resample(uT(iii,:),cumsum(Tvec(1:1:end-1)));
end
delta = tre(2);
Psi0 = uT(:,1:1:end-1);
[Ux,Sx,Vx] = svd(Psi0,'econ'); %max(Sx(:))
%%
%     close all;
%     clc;
[row,col] = size(f);                    %size of the signal
r = 10;
Psi1 = uT(:,2:1:end);
Uxr = Ux(:,[1:1:r]);
Vxr = Vx(:,[1:1:r]);
Sxr = Sx(1:1:r,1:1:r);

X = Uxr'*Psi0;
Y = Uxr'*Psi1;
%AX + XB = C  X=?
%our AXX^T+XX^TA=XY^T+YX^T A=?
A = sylvester(X*X',X*X',X*Y'+Y*X');
%
% A = Uxr'*Psi1*Vxr*inv(Sxr);
% [R U V] = poldecomp(A);
[V,D,~] = eig(A);
D = diag(D);%ind = find(D>0); D=D(ind);V=V(:,ind);%Uxr = Uxr(:,ind);

%%
x0 = Uxr'*f(:);
phi = Uxr*V;
coe = V'*x0;
figure(123)
for kkk=1:1:r
    phiTemp = coe(kkk)*phi(:,kkk);
    subplot(1,r,kkk);imshow(reshape(phiTemp,row,col),[])
end
% coe = phi(:,1)'*f(:);

filterRow = diag(ones(1,r));
fkova = phi*filterRow*coe;
figure('Name','reconstruction');imshow(reshape(fkova,row,col),[]);
err = f(:)-fkova;
figure();imshow(reshape(err,row,col),[]);
disp(['norm on the err ',num2str(norm(err))])


for kkk=1:1:r
    tempPhi = coe(kkk)*reshape((phi(:,kkk)),row,col);
    pTempPhi = lapi(tempPhi,p);
%     lambda = -(pTempPhi(:)'*tempPhi(:))/(norm(tempPhi(:))^2);
    lambda = -(norm(pTempPhi(:))^2)/(pTempPhi(:)'*tempPhi(:));
    lambda = lambda*(1-D(kkk))/delta;
    TT(kkk) =  1/lambda/(2-p);
end
figure(20);plot(real(D),imag(D),'.','MarkerSize',30)
for kkk=1:1:r
    text(real(D(kkk)),imag(D(kkk))+0.2*(-1)^kkk,[num2str(TT(kkk)),',',num2str(coe(kkk)^2)],'FontSize',14)
end
% figure();stem(TT,coe.^2,'LineWidth',8);



toc

%
addpath('../');
% clear all;
% close all;
% clc;
[row,col] = size(f);                    %size of the signal
norm(f(:))^2
norm(coe)^2




maxT = 4.2;
tPoints = [0.015 0.075 0.2 1]*maxT;

% fkova1
ind = find(TT<=tPoints(1));
filterDMD = zeros(1,length(TT)); filterDMD(ind) = 1;
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold on;
% filterDMD = TT<=tPoints(1);
% filterDMD = TT<0.2;
fkova1 = reshape(phi*diag(coe)*filterDMD',row,col);
h = figure(81);imshow(fkova1,[]);%h2.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
h.InnerPosition(3)=4*col;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=4*row;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('Zebra_DMD_F1_blind',h,h.InnerPosition(3),h.InnerPosition(4))
% fkova2
ind = find(tPoints(1)<TT&TT<=tPoints(2));
filterDMD = zeros(1,length(TT)); filterDMD(ind) = 1;
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold on;
% filterDMD = tPoints(1)<TT&TT<=tPoints(2);
% filterDMD = TT<0.2;
fkova2 = reshape(phi*diag(coe)*filterDMD',row,col);
h = figure(82);imshow(fkova2,[]);%h2.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
h.InnerPosition(3)=4*col;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=4*row;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('Zebra_DMD_F2_blind',h,h.InnerPosition(3),h.InnerPosition(4))
% fkova3
ind = find(tPoints(2)<TT&TT<=tPoints(3));
filterDMD = zeros(1,length(TT)); filterDMD(ind) = 1;
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold on;
% filterDMD = TT<0.2;
fkova3 = reshape(phi*diag(coe)*filterDMD',row,col);
h = figure(83);imshow(fkova3,[]);%h2.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
h.InnerPosition(3)=4*col;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=4*row;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('Zebra_DMD_F3_blind',h,h.InnerPosition(3),h.InnerPosition(4))
% fkova4
ind = find(tPoints(3)<TT&TT<=100);
filterDMD = zeros(1,length(TT)); filterDMD(ind) = 1;
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold off;
% filterDMD = TT<0.2;
fkova4 = reshape(phi*diag(coe)*filterDMD',row,col);
h = figure(84);imshow(fkova4,[]);%h2.Children.Colormap = jet;
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
h.InnerPosition(3)=4*col;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=4*row;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('Zebra_DMD_F4_blind',h,h.InnerPosition(3),h.InnerPosition(4))

h1=figure(701);
set(gca,'FontSize',90);grid on;
set(gca,'Ytick',[0:25:175]);
set(gca,'TickLabelInterpreter','latex')
set(gca,'Xtick',[0:1:5]);
xlim([0,4.5])
write_pdf_New_Image('DMD_Zebra_Spec_blind',h1,1500,1000)