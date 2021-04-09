%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% p-Laplace operator
%% according to "Stable Explicit p-Laplacian Flows based on Nonlinear Eigenvalue Analysis"
%% Please cite
%@inproceedings{cohen2019stable,
%  title={Stable explicit p-laplacian flows based on nonlinear eigenvalue analysis},
%  author={Cohen, Ido and Falik, Adi and Gilboa, Guy},
%  booktitle={International Conference on Scale Space and Variational Methods in Computer Vision},
%  pages={315--327},
%  year={2019},
%  organization={Springer}
%}
function Delta_pu = lapi(u,p)

[grad_x,grad_y] = grad(u);
theta = atan2(grad_y,grad_x);
cosTH = cos(theta);
sinTH = sin(theta);

grad_x2 = grad_x.^2;
grad_y2 = grad_y.^2;
aGrad = sqrt(grad_x2 + grad_y2);
aGradP = aGrad.^(p-1);

Delta_pu = div(cosTH.*aGradP,sinTH.*aGradP);
