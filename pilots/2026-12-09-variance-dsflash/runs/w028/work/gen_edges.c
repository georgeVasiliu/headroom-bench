#include <stdio.h>
#include <stdlib.h>
int main(){
    FILE*f=fopen("edges.txt","w");
    int N=23;
    for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
    for(int wx=-N;wx<=N;wx++)for(int wy=-N;wy<=N;wy++){
        if(wx==0&&wy==0)continue;
        int ax=qx+wx, ay=qy+wy, bx=qx+3*wx, by=qy+3*wy;
        if(ax<0||ax>=N||ay<0||ay>=N||bx<0||bx>=N||by<0||by>=N)continue;
        // P = Q+3w (far), R = Q+w (middle): P+2Q=3R check: (q+3w)+2q = 3q+3w = 3(q+w) yes
        fprintf(f,"%d %d %d %d %d %d\n",qx,qy,ax,ay,bx,by);
    }
    fclose(f);return 0;
}
