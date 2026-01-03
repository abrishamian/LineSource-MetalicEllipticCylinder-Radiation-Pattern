       % matlab file for your plot ( remove c and use it in matlab)
       close all
       clear all
       clc
       load s1.p;
       load s2.p;
       load s3.p;
       h= polar( s1(:,1),s1(:,2)/max(s1(:,2)),'b');
       set(h,'linewidth',2);
       hold;
       h= polar( s2(:,1),s2(:,2)/max(s2(:,2)),'r*'); 
       set(h,'linewidth',2);
       h= polar( s3(:,1),s3(:,2)/max(s3(:,2)),'g-.'); 
       set(h,'linewidth',2);
       title('Radiation pattern of a line source near a conducting Elliptic Cylinder' )
       gtext('A=\lambda/4, B=A/2 , h=2B')
       legend('Exact','MoM', 'FDTD') 
       pause(5)      
       print -djpeg -r200 ConEL1.jpg
       close all
