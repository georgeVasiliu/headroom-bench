#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H;
int shapes[8][7][2]; int nsh;
int board[40][40];
int best,bestWaste;
long nodes;
int wasteLimit;
int solve(int placed,int waste){
    nodes++;
    if(placed>best){best=placed; }
    int x=-1,y=-1;
    for(int j=0;j<H && x<0;j++)for(int i=0;i<W;i++) if(!board[j][i]){x=i;y=j;break;}
    if(x<0) return 1;
    // bound: count free
    int freec=0; for(int j=0;j<H;j++)for(int i=0;i<W;i++) if(!board[j][i]) freec++;
    if(placed + freec/7 <= best) return 0;
    for(int s=0;s<nsh;s++){
        for(int k=0;k<7;k++){
            int ox=x-shapes[s][k][0], oy=y-shapes[s][k][1];
            int ok=1;
            for(int m=0;m<7;m++){int px=((ox+shapes[s][m][0])%W+W)%W, py=((oy+shapes[s][m][1])%H+H)%H;
                if(board[py][px]){ok=0;break;}}
            if(!ok) continue;
            for(int m=0;m<7;m++){int px=((ox+shapes[s][m][0])%W+W)%W, py=((oy+shapes[s][m][1])%H+H)%H; board[py][px]=1;}
            solve(placed+1,waste);
            for(int m=0;m<7;m++){int px=((ox+shapes[s][m][0])%W+W)%W, py=((oy+shapes[s][m][1])%H+H)%H; board[py][px]=0;}
        }
    }
    if(waste<wasteLimit){ board[y][x]=1; solve(placed,waste+1); board[y][x]=0; }
    return 0;
}
int main(int argc,char**argv){
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int ns=0;
    for(int t=0;t<8;t++){
        int c[7][2];
        for(int i=0;i<7;i++){int x=P[i][0],y=P[i][1];
            if(t&4) x=-x;
            for(int r=0;r<(t&3);r++){int nx=y,ny=-x;x=nx;y=ny;}
            c[i][0]=x;c[i][1]=y;}
        int mx=99,my=99; for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
        for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
        for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(c[i][0]>c[j][0]||(c[i][0]==c[j][0]&&c[i][1]>c[j][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}
        int dup=0;
        for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++) if(seen[s][i][0]!=c[i][0]||seen[s][i][1]!=c[i][1]) eq=0; if(eq)dup=1;}
        if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=c[i][0];seen[ns][i][1]=c[i][1];}ns++;}
    }
    nsh=ns; memcpy(shapes,seen,sizeof(shapes));
    for(int a=1;a<argc;a++){
        int w,h; sscanf(argv[a],"%dx%d",&w,&h);
        W=w;H=h; memset(board,0,sizeof(board));
        best=0; nodes=0; wasteLimit=(w*h)/7; // allow generous
        solve(0,0);
        printf("%dx%d: max=%d  (area %d, ceil %d) nodes=%ld\n",w,h,best,w*h,w*h/7,nodes);
        fflush(stdout);
    }
    return 0;
}
