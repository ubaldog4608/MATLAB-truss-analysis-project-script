%This is script solution to matlab truss analysis project
clear all; clf; clc;
%Creating truss
%Arbitrary coordinate system at point A as origin or bottom left of truss
Joints=[0,0;3.8,1.3029;3.8,0;7,2.4;7,0;10.2,1.3029;10.2,0;14,0];
%Extracting individual coordinates for x and y from joint coordinates
xcoord=Joints(:,1);
ycoord=Joints(:,2);
labels=['A','B','C','D','E','F','G','H'];
%rewriting each member as a number where starting at A=1 to H=8 to be able
%to graph easier and represent connectivity
members=[1,2;1,3;2,3;2,4;3,4;3,5;4,5;5,7;4,7;4,6;6,7;6,8;7,8];
%Plotting the truss
hold on
for i=1:length(members)
    n1=members(i,1);
    n2=members(i,2);
line([xcoord(n1),xcoord(n2)],[ycoord(n1),ycoord(n2)],'LineWidth',3)
end 
%Adjusting graph and adding descriptors
title('Truss structure drawing/plot');
xlabel('X direction');
ylabel('Y direction');
axis equal;
grid on;
%now using a loop to display corresponding joint letters and add joint
%points
for i=1:length(Joints);
    x=xcoord(i);
    y=ycoord(i);
    plot(x,y,'k.','MarkerSize',25,'MarkerFaceColor','k','MarkerEdgeColor','k')
    text(x+0.04,y+0.5,labels(i),"FontSize",20)
end
hold off
%Solving for reactions through analysis 
syms Ax Ay Hx Hy
%Moment about A to find HY
MA=-10.5*3.8-7*9.6-10.2*10.5-5.7*14+Hy*14==0;
HY=solve(MA,Hy);
%Net force y direction = 0 to find AY
Fy=-5.7-10.5-9.6-10.5-5.7+HY+Ay==0;
AY=solve(Fy,Ay);
%No other forces in x direction so AX=0
Fx=Ax==0;
numofjoints=input('Please enter the number of joints: ');
jointlabels=1:numofjoints;
syms AB AC BC BD CD CE DE DF DG EG FG FH GH; 
F=NaN(length(jointlabels),2);
%Before beginning this section its recommended to find all angles from
%members and forces to positive x axis and eliminate any 0 force members to
%make solving easier also use matlab reference paper to have all angles and
%enter values easily
for i=1:length(jointlabels);
    fprintf('Joint %d which is letter %s\r',i,labels(i));
forces=input(['Please enter known forces magnitude acting on ' ...
    'joints in form of a matrix such as [10,29,68...] (include newly ' ...
    'found forces)(if solved press enter to skip): ']);
trusscomp=input(['Now put all unknown truss members at this joint in a matrix' ...
    ' with first letter being the current joint and in alphabetical order such as ' ...
     '[AB,AC,AD...](if all solved press enter to skip): ']);
%Angles should be measured in a way that accounts for direction 
%For example all downward concentrated loads should not be 90 rather the
%tail should be on the joint and then measured that way which you will find
%to be 270
ang=input(['Please input the angles from pos x axis for ALL external forces first and then truss members ' ...
    'in form of a matrix in order of how the forces and members were entered (enter 0 if all solved): ']);
if length(forces)==2 & length(trusscomp)==2
Fx=forces(1)*cosd(ang(1))+forces(2)*cosd(ang(2))+trusscomp(1)*cosd(ang(3))+trusscomp(2)*cosd(ang(4))==0;
Fy=forces(1)*sind(ang(1))+forces(2)*sind(ang(2))+trusscomp(1)*sind(ang(3))+trusscomp(2)*sind(ang(4))==0;
solution=(solve([Fx,Fy],[trusscomp(1),trusscomp(2)]));
F(i,1)=double(solution.(char(trusscomp(1))));
F(i,2)=double(solution.(char(trusscomp(2))));
C=struct2cell(solution);
h=C{1};
y=C{2};
fprintf(['For Joint %s the solutions of the two unknown members %s and %s ' ...
' are %.3f and %.3f\r'],labels(i),char(trusscomp(1)),char(trusscomp(2)),h,y);
elseif length(forces)==3 & length(trusscomp)==2
Fx=forces(1)*cosd(ang(1))+forces(2)*cosd(ang(2))+forces(3)*cosd(ang(3))+trusscomp(1)*cosd(ang(4))+trusscomp(2)*cosd(ang(5))==0;
Fy=forces(1)*sind(ang(1))+forces(2)*sind(ang(2))+forces(3)*sind(ang(3))+trusscomp(1)*sind(ang(4))+trusscomp(2)*sind(ang(5))==0;
solution=(solve([Fx,Fy],[trusscomp(1),trusscomp(2)]));
F(i,1)=double(solution.(char(trusscomp(1))));
F(i,2)=double(solution.(char(trusscomp(2))));
C=struct2cell(solution);
h=C{1};
y=C{2};
fprintf(['For Joint %s the solutions of the two unknown members %s and %s ' ...
' are %.3f and %.3f\r'],labels(i),char(trusscomp(1)),char(trusscomp(2)),h,y);
elseif length(forces)==4 & length(trusscomp)==2
Fx=forces(1)*cosd(ang(1))+forces(2)*cosd(ang(2))+forces(3)*cosd(ang(3))+forces(4)*cosd(ang(4))+trusscomp(1)*cosd(ang(5))+trusscomp(2)*cosd(ang(6))==0;
Fy=forces(1)*sind(ang(1))+forces(2)*sind(ang(2))+forces(3)*sind(ang(3))+forces(4)*sind(ang(4))+trusscomp(1)*sind(ang(5))+trusscomp(2)*sind(ang(6))==0;
solution=(solve([Fx,Fy],[trusscomp(1),trusscomp(2)]));
F(i,1)=double(solution.(char(trusscomp(1))));
F(i,2)=double(solution.(char(trusscomp(2))));
C=struct2cell(solution);
h=C{1};
y=C{2};
fprintf(['For Joint %s the solutions of the two unknown members %s and %s ' ...
' are %.3f and %.3f\r'],labels(i),char(trusscomp(1)),char(trusscomp(2)),h,y);
elseif length(forces)==2 & length(trusscomp)==1
Fx=forces(1)*cosd(ang(1))+forces(2)*cosd(ang(2))+trusscomp(1)*cosd(ang(3))==0;
h=solve(Fx,trusscomp(1));
F(i,1)=double(h);
F(i,2)=0;
fprintf(['For Joint %s the solution for the unknown member %s ' ...
' is %.3f\r'],labels(i),char(trusscomp(1)),h);
elseif length(forces)==3 & length(trusscomp)==1
Fx=forces(1)*cosd(ang(1))+forces(2)*cosd(ang(2))+forces(3)*cosd(ang(3))+trusscomp(1)*cosd(ang(4))==0;
h=solve(Fx,trusscomp(1));
F(i,1)=double(h);
F(i,2)=0;
fprintf(['For Joint %s the solutions of the unknown member %s ' ...
' is %.3f\r'],labels(i),char(trusscomp(1)),h);
elseif length(forces)==1 & length(trusscomp)==1
Fx=forces(1)*cosd(ang(1))+trusscomp(1)*cosd(ang(2))==0;
h=solve(Fx,trusscomp(1));
F(i,1)=double(h);
F(i,2)=0;
fprintf(['For Joint %s the solution for the unknown member %s ' ...
' is %.3f\r'],labels(i),char(trusscomp(1)),h);
elseif ang==0
    fprintf('Congratulations you have solved your truss problem entirely\r')
    break;
end
end
F;
%giving corresponding values to the solutions for each member which was
%found and stored in the matrix F
AB=F(1,1);
AC=F(1,2);
BC=F(2,1);
BD=F(2,2);
CD=F(3,1);
CE=F(3,2);
DE=0; %Before beginning DE can be found to be a zero force member
DF=F(4,1);
DG=F(4,2);
EG=F(5,1);
FG=F(6,1);
FH=F(6,2);
GH=F(7,1);
%Writing every value as a row vector to prepare to input in table
x=[AB,AC,BC,BD,CD,CE,DE,DF,DG,EG,FG,FH,GH];
%Now checking any value that was obtained as negative and converting
%to positive so it shows as magnitude
while any(x<0);
    for i=1:length(x);
        if x(i)<0;
            x(i)=-1*x(i);
        end 
    end 
end 
%storing new magnitude only values in xcorrected
xcorrected=x;
%creating string matrix to represent members
members2=["AB","AC","BC","BD","CD","CE","DE","DF","DG","EG","FG","FH","GH"];
members=members2';
magnitudes_of_members_kN=xcorrected';
%Displaying everything found into a table
fprintf('Table of all members and their corresponding magnitudes\r')
T=table(members,magnitudes_of_members_kN)

















   