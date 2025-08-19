clc
clearvars
close all
a = 0;
b = 1;
c = 0;
d = 1;
h = .05;
dist_type =    'Uniform' %'Halton' %'Uniform';   Uniform
domain_type = 5; % 1= Rectangular domain; 2=Eliptical domain; 3=Irregular Domain; 4 = Irregular Domain
Points = Omega(a,b,c,d,h,dist_type,domain_type);
X_i = Points{1,1};
X_b = Points{2,1};
plot(X_i(:,1),X_i(:,2),'r.')
hold on
plot(X_b(:,1),X_b(:,2),'b.')


