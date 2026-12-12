#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N=47,M=47,NN=2209;
static int base[8][7][2]; static int norient;
static int PLN; static int (*PL)[7][2];
static unsigned char occ[4096];
static int chosen[4096]; static int nchosen;
static int best[4096]; static int nbest;
static unsigned long long rng=88172645463325252ULL;
static inline unsigned long long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static int perm[200000];
int main(int argc,char**argv){
    int iters=atoi(argv[1]); rng=atoll(argv[2])|1;
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof P); int cnt=0;
    for(int r=0;r<4;r++){
        for(int f2=0;f2<2;f2++){
            int mx=999,my=999; int tmp[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f2)x=-x; tmp[i][0]=x; tmp[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
            for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int found=0;
            for(int o=0;o<cnt;o++){int s=1;for(int i=0;i<7;i++)if(base[o][i][0]!=tmp[i][0]||base[o][i][1]!=tmp[i][1]){s=0;break;} if(s){found=1;break;}}
            if(!found){for(int i=0;i<7;i++){base[cnt][i][0]=tmp[i][0];base[cnt][i][1]=tmp[i][1];}cnt++;}
        }
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof cur);
    }
    norient=cnt;
    PL=malloc(sizeof(int)*8*4096*7*2); PLN=0;
    for(int o=0;o<norient;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(base[o][i][0]+1>w)w=base[o][i][0]+1; if(base[o][i][1]+1>h)h=base[o][i][1]+1;}
        for(int ty=0;ty+h<=M;ty++)for(int tx=0;tx+w<=N;tx++){
            for(int i=0;i<7;i++){PL[PLN][i][0]=tx+base[o][i][0];PL[PLN][i][1]=ty+base[o][i][1];}
            PLN++;
        }
    }
    fprintf(stderr,"placements %d\n",PLN);
    nbest=0;
    for(int it=0;it<iters;it++){
        for(int i=0;i<PLN;i++)perm[i]=i;
        for(int i=PLN-1;i>0;i--){int j=(int)(xr()%(unsigned)(i+1));int t=perm[i];perm[i]=perm[j];perm[j]=t;}
        memset(occ,0,NN); nchosen=0;
        for(int q=0;q<PLN;q++){
            int p=perm[q]; int ok=1;
            for(int k=0;k<7;k++) if(occ[PL[p][k][1]*N+PL[p][k][0]]){ok=0;break;}
            if(!ok)continue;
            for(int k=0;k<7;k++) occ[PL[p][k][1]*N+PL[p][k][0]]=1;
            chosen[nchosen++]=p;
        }
        if(nchosen>nbest){nbest=nchosen;memcpy(best,chosen,4*nchosen);
            fprintf(stderr,"iter %d best %d\n",it,nbest);
            FILE*f=fopen("best_greedy.txt","w");
            for(int i=0;i<nchosen;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",PL[best[i]][k][0],PL[best[i]][k][1]);fprintf(f,"\n");}
            fclose(f);
        }
    }
    printf("%d\n",nbest);
    return 0;
}
