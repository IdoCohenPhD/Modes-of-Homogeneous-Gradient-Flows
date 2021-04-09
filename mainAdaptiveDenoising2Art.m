close all;
clear all;
clc;


%% load data and define path
addpath('./pLaplace');
p = 1.01;

%% initial flow and elemntary characterizations
f = imread('./zebra_media_gmu.jpg');
f = double(rgb2gray(f));
% f = imresize(f,0.16);
disp(['length of f ',num2str(length(f(:)))]);
f = f - mean(f(:));                     %zero mean signal
f = double(f)/double(max(f(:)));
initf = f;

[row,col] = size(f);                    %size of the signal
h=figure(29);imshow(f,[])                 %showing the signal f for the article
h.InnerPosition(3)=col;                 %adjust the window to the image
h.InnerPosition(4)=row;    %adjust the window to the image
ha = gca;set(ha,'position',[0 0 1 1]);  %adjust the window to the image [left bottom width height]
h = gcf;set(h,'color','w');             %something with the frame maybe...
drawnow;                                %draw now
write_pdf_New_Image('fullZebra',h,h.InnerPosition(3),h.InnerPosition(4))

rng(41011);
a = 0.2;
disp(['a = ',num2str(a)])
noiseImage = a*randn(size(f));
noiseImage = noiseImage-mean(noiseImage(:));
signal2noise = (norm(f(:))/norm(noiseImage(:)))^2;
%disp(['SNR = ',num2str(signal2noise)])
f = f+noiseImage;
psnr(f,initf)
%f = f-mean(f(:));

[row,col] = size(f);                    %size of the signal
h=figure(30);imshow(f,[])                 %showing the signal f for the article
h.InnerPosition(3)=col;                 %adjust the window to the image
h.InnerPosition(4)=row;    %adjust the window to the image
ha = gca;set(ha,'position',[0 0 1 1]);  %adjust the window to the image [left bottom width height]
h = gcf;set(h,'color','w');             %something with the frame maybe...
drawnow;                                %draw now
write_pdf_New_Image('fullNoiseZebra',h,h.InnerPosition(3),h.InnerPosition(4))


u = f;
%     checkOut = zeros(size(f));
delta = 0.5;
numItr = 2^11;
tic
%% p-flow

uT = zeros(length(f(:)),numItr);
dtT = zeros(1,numItr);
tic
for iii=1:1:numItr
    uT(:,iii)=u(:);
    ut = lapi(u,p);
    dt = -delta*((ut(:)'*u(:)))/(norm(ut(:))^2);
    dtT(iii) = dt;
    u = u+ut*dt;
    if(mod(iii,floor(numItr/10))==0)
        figure(26);imagesc(u);colorbar;
    end
end
toc


%%
% clear all;
% load('donkyAnalysis.mat')
Psi0 = uT(:,1:1:end-1);
[Ux,Sx,Vx] = svd(Psi0,'econ'); %max(Sx(:))
%%
%     close all;
%     clc;
[row,col] = size(f);                    %size of the signal
r = 50;
Psi1 = uT(:,2:1:end);
Uxr = Ux(:,[1:1:r]);
Vxr = Vx(:,[1:1:r]);
Sxr = Sx(1:1:r,1:1:r);

X = Uxr'*Psi0;
Y = Uxr'*Psi1;
%AX + XB = C  X=?
%our AXX^T+XX^TA=XY^T+YX^T
F = sylvester(X*X',X*X',X*Y'+Y*X');
%
% A = Uxr'*Psi1*Vxr*inv(Sxr);
% [R U V] = poldecomp(A);
[V,D,~] = eig(F);
D = diag(D);%ind = find(D>0); D=D(ind);V=V(:,ind);%Uxr = Uxr(:,ind);
figure(20);plot(real(D),imag(D),'.')
figure(21);plot(real(D),(1-D)/delta,'.')
%%
%newr = length(D);
x0 = Uxr'*f(:);
phi = Uxr*V;
coe = V'*x0;
% figure(123)
% for kkk=1:1:newr
%     phiTemp = coe(kkk)*phi(:,kkk);
%     subplot(1,newr,kkk);imshow(reshape(phiTemp,row,col),[])
% end
% coe = phi(:,1)'*f(:);

% filterRow = diag(ones(1,newr));
% fkova = phi*filterRow*coe;
% figure('Name','reconstruction');imshow(reshape(fkova,row,col),[]);
% err = f(:)-fkova;
% figure();imshow(reshape(err,row,col),[]);
% disp(['norm on the err ',num2str(norm(err))])


for kkk=1:1:r
       
    tempPhi = coe(kkk)*reshape(real(phi(:,kkk)),row,col);
    pTempPhi = lapi(reshape(tempPhi,row,col),p);
%     lambda = -(pTempPhi(:)'*tempPhi(:))/(norm(tempPhi(:))^2);
    lambda = -(norm(pTempPhi(:))^2)/(pTempPhi(:)'*tempPhi(:));
    lambda = lambda*(1-D(kkk))/delta;
    
    TT(kkk) =  1/lambda/(2-p);
end


figure();stem(TT,coe.^2,'LineWidth',8,'Marker','.','MarkerSize',30);


toc

%
addpath('../');
% clear all;
% close all;
% clc;
[row,col] = size(f);                    %size of the signal
norm(f(:))^2
norm(coe)^2



%%
% fkova1
th = 0.25;
ind = find(TT<=th);
filterDMD = zeros(1,length(TT)); filterDMD(ind) = 1;
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold on;
% filterDMD = TT<=tPoints(1);
% filterDMD = TT<0.2;
fkova1 = reshape(phi*diag(coe)*filterDMD',row,col);


ind = find(TT>th);
h1=figure(701);stem(TT(ind),coe(ind).^2,'LineWidth',8,'Marker','.','MarkerSize',30);hold off;
write_pdf_New_Image('FilteredZebraSpec',h1,2000,1000)
% h = figure(81);imshow(fkova1,[]);%h2.Children.Colormap = jet;
% % set(gca,'Xtick',[80]);
% % set(gca,'Ytick',[80]);
% h.InnerPosition(3)=col;%hh=colorbar;hh.FontSize = 40;
% drawnow;
% h.InnerPosition(4)=row;%floor(h.InnerPosition(3));
% ha = gca;
% set(ha,'position',[0 0 1 1]); %[left bottom width height]

h = figure(82);imshow(f-fkova1,[]);%h2.Children.Colormap = jet;
psnr(f-fkova1,initf)
% set(gca,'Xtick',[80]);
% set(gca,'Ytick',[80]);
h.InnerPosition(3)=col;%hh=colorbar;hh.FontSize = 40;
drawnow;
h.InnerPosition(4)=row;%floor(h.InnerPosition(3));
ha = gca;
set(ha,'position',[0 0 1 1]); %[left bottom width height]
write_pdf_New_Image('FilteredZebra',h,h.InnerPosition(3),h.InnerPosition(4))
% fkova2
