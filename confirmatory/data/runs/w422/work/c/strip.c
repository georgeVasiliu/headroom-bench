#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int w,L;
static int nsh; static int sh[8][7][2]; static int shmaxdx[8],shmaxdy[8];
static int *dp,*dp2;
static int occ[4];
static int curPieces[8]; static int curNP;
static int cx;
static int transNS[4096], transVal[4096], nTrans;
static int seenVal[1<<21]; static int seenIdx[1<<21];
static int targetNS=-1, targetVal=-1, found;
static int capPieces[8]; static int capN;
static void rec(int placed){
    int r=-1;
    for(int i=0;i<w;i++) if(!((occ[0]>>i)&1)){r=i;break;}
    if(r<0){
        int ns=occ[1]|(occ[2]<<w)|(occ[3]<<(2*w));
        if(targetNS>=0 && ns==targetNS && placed==targetVal && !found){
            found=1; capN=curNP; for(int i=0;i<curNP;i++) capPieces[i]=curPieces[i];
        }
        if(targetNS>=0) return;
        if(seenVal[ns]<0){ seenVal[ns]=placed; seenIdx[ns]=nTrans; transNS[nTrans]=ns; transVal[nTrans]=placed; nTrans++; }
        else if(seenVal[ns]<placed){ seenVal[ns]=placed; transVal[seenIdx[ns]]=placed; }
        return;
    }
    for(int o=0;o<nsh;o++){
        if(cx+shmaxdx[o]>=L) continue;
        for(int k=0;k<7;k++){
            if(sh[o][k][0]!=0) continue;
            int ry=r-sh[o][k][1];
            if(ry<0) continue;
            if(ry+shmaxdy[o]>=w) continue;
            int ok=1;
            for(int m=0;m<7;m++){int dx=sh[o][m][0], dy=ry+sh[o][m][1]; if((occ[dx]>>dy)&1){ok=0;break;}}
            if(!ok) continue;
            for(int m=0;m<7;m++){int dx=sh[o][m][0], dy=ry+sh[o][m][1]; occ[dx]|=1<<dy;}
            curPieces[curNP++]=o*100+ry;
            rec(placed+1);
            curNP--;
            for(int m=0;m<7;m++){int dx=sh[o][m][0], dy=ry+sh[o][m][1]; occ[dx]&=~(1<<dy);}
            if(targetNS>=0 && found) return;
        }
    }
    occ[0]|=1<<r;
    rec(placed);
    occ[0]&=~(1<<r);
}
static int enumerate(int state,int x){
    int A=state&((1<<w)-1), B=(state>>w)&((1<<w)-1), C=(state>>(2*w))&((1<<w)-1);
    occ[0]=A;occ[1]=B;occ[2]=C;occ[3]=0; curNP=0; cx=x; nTrans=0; targetNS=-1;
    rec(0);
    for(int i=0;i<nTrans;i++) seenVal[transNS[i]]=-1;
    return nTrans;
}
int main(int argc,char**argv){
    w=atoi(argv[1]); L=atoi(argv[2]);
    const char*outf = argc>3?argv[3]:"/work/stripout.txt";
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
    nsh=ns; memcpy(sh,seen,sizeof(sh));
    for(int o=0;o<nsh;o++){int mx=0,my=0;for(int m=0;m<7;m++){if(sh[o][m][0]>mx)mx=sh[o][m][0];if(sh[o][m][1]>my)my=sh[o][m][1];}shmaxdx[o]=mx;shmaxdy[o]=my;}
    int NS=1<<(3*w);
    dp=malloc(sizeof(int)*NS); dp2=malloc(sizeof(int)*NS);
    int *alldp=malloc((long)sizeof(int)*NS*(L+1));
    for(int i=0;i<NS;i++) seenVal[i]=-1;
    for(int i=0;i<NS;i++) dp[i]=-1;
    dp[0]=0;
    memcpy(alldp,dp,sizeof(int)*NS);
    for(int x=0;x<L;x++){
        for(int i=0;i<NS;i++) dp2[i]=-1;
        for(int s=0;s<NS;s++){
            if(dp[s]<0) continue;
            int nt=enumerate(s,x);
            for(int i=0;i<nt;i++){int nsi=transNS[i]; int v=dp[s]+transVal[i]; if(dp2[nsi]<v) dp2[nsi]=v;}
        }
        memcpy(dp,dp2,sizeof(int)*NS);
        memcpy(alldp+(long)(x+1)*NS,dp,sizeof(int)*NS);
        if(getenv("DBG")){ printf("after x=%d:",x); for(int i=0;i<NS;i++) if(dp[i]>=0) printf(" [%d]=%d",i,dp[i]); printf("\n"); }
    }
    printf("strip %dx%d max=%d\n",w,L,dp[0]);
    /* parent pointers */
    int *par=malloc((long)sizeof(int)*NS*(L+1));
    for(long i=0;i<(long)NS*(L+1);i++) par[i]=-1;
    for(int i=0;i<NS;i++) dp[i]=-1;
    dp[0]=0;
    memcpy(alldp,dp,sizeof(int)*NS);
    for(int x=0;x<L;x++){
        for(int i=0;i<NS;i++) dp2[i]=-1;
        for(int s=0;s<NS;s++){
            if(dp[s]<0) continue;
            int nt=enumerate(s,x);
            for(int i=0;i<nt;i++){int nsi=transNS[i]; int v=dp[s]+transVal[i];
                if(dp2[nsi]<v){ dp2[nsi]=v; par[(long)(x+1)*NS+nsi]=s; }}
        }
        memcpy(dp,dp2,sizeof(int)*NS);
        memcpy(alldp+(long)(x+1)*NS,dp,sizeof(int)*NS);
    }
    /* backward chain */
    int chain[256]; int s=0; int bad=0;
    chain[L]=0;
    for(int x=L-1;x>=0;x--){ int p=par[(long)(x+1)*NS+chain[x+1]]; if(p<0){bad=1;break;} chain[x]=p; }
    FILE*f=fopen(outf,"w");
    if(!bad){
      for(int x=0;x<L;x++){
        int cs=chain[x], ns=chain[x+1];
        int nt=enumerate(cs,x);
        int ok=0;
        for(int i=0;i<nt;i++){
            if(transNS[i]==ns && alldp[(long)x*NS+cs]+transVal[i]==alldp[(long)(x+1)*NS+ns]){
                int A=cs&((1<<w)-1), B=(cs>>w)&((1<<w)-1), C=(cs>>(2*w))&((1<<w)-1);
                occ[0]=A;occ[1]=B;occ[2]=C;occ[3]=0; curNP=0; cx=x; targetNS=ns; targetVal=transVal[i]; found=0;
                rec(0); targetNS=-1;
                for(int q=0;q<capN;q++){ int o=capPieces[q]/100, ry=capPieces[q]%100;
                    fprintf(f,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",
                        x+sh[o][0][0], ry+sh[o][0][1], x+sh[o][1][0], ry+sh[o][1][1], x+sh[o][2][0], ry+sh[o][2][1],
                        x+sh[o][3][0], ry+sh[o][3][1], x+sh[o][4][0], ry+sh[o][4][1], x+sh[o][5][0], ry+sh[o][5][1],
                        x+sh[o][6][0], ry+sh[o][6][1]);
                }
                ok=1; break;
            }
        }
        if(!ok){ printf("reconstruct fail x=%d\n",x); break; }
      }
    } else printf("chain fail\n");
    fclose(f);
    return 0;
}
