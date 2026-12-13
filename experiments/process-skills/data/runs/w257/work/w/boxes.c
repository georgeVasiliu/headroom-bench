#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int SH[8][7][2]; static int nsh;
#define MAXC 5000
#define MAXPL 30000
static int W,H;
static int pc[MAXPL][7]; static int np;
static int pstart[MAXC+1], plist[MAXPL*7];
static char occ[MAXC];
static int bestk, ck;
static long nodes, ncap;
static double t0, tl;
static double now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void build_shapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int ns=0; int cur[7][2];
    for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int r=0;r<4;r++){
        for(int f=0;f<2;f++){
            int t[7][2];
            for(int i=0;i<7;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
            int mx=1000,my=1000;
            for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
            for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
                    int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
            int dup=0;
            for(int k=0;k<ns;k++){int same=1;
                for(int i=0;i<7;i++)if(seen[k][i][0]!=t[i][0]||seen[k][i][1]!=t[i][1]){same=0;break;}
                if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
        }
        int t2[7][2];
        for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
        memcpy(cur,t2,sizeof(t2));
    }
    nsh=ns;
    for(int k=0;k<nsh;k++)for(int i=0;i<7;i++){SH[k][i][0]=seen[k][i][0];SH[k][i][1]=seen[k][i][1];}
}
static int setup(int w,int h){
    W=w;H=h;np=0;
    for(int k=0;k<nsh;k++){
        int sw=0,sh=0;
        for(int i=0;i<7;i++){if(SH[k][i][0]>sw)sw=SH[k][i][0];if(SH[k][i][1]>sh)sh=SH[k][i][1];}
        sw++;sh++;
        if(sw>W||sh>H)continue;
        for(int dx=0;dx+sw<=W;dx++)for(int dy=0;dy+sh<=H;dy++){
            if(np>=MAXPL)return 0;
            for(int i=0;i<7;i++)pc[np][i]=(dy+SH[k][i][1])*W+dx+SH[k][i][0];
            np++;
        }
    }
    int tot=W*H; int cnt[MAXC]; memset(cnt,0,sizeof(int)*tot);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cnt[pc[p][i]]++;
    int s=0;
    for(int c=0;c<tot;c++){pstart[c]=s;s+=cnt[c];}
    pstart[tot]=s;
    int fill[MAXC]; memcpy(fill,pstart,sizeof(int)*tot);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)plist[fill[pc[p][i]]++]=p;
    memset(occ,0,tot);
    return 1;
}
static void dfs(int idx,int avail){
    if(ck+avail/7<=bestk) return;
    if(nodes++>ncap) return;
    int tot=W*H;
    while(idx<tot&&occ[idx])idx++;
    if(idx>=tot){ if(ck>bestk)bestk=ck; return; }
    for(int k=pstart[idx];k<pstart[idx+1];k++){
        int p=plist[k],ok=1;
        for(int j=0;j<7;j++)if(occ[pc[p][j]]){ok=0;break;}
        if(!ok)continue;
        for(int j=0;j<7;j++)occ[pc[p][j]]=1;
        ck++; dfs(idx+1,avail-7); ck--;
        for(int j=0;j<7;j++)occ[pc[p][j]]=0;
        if(nodes>ncap)return;
    }
    occ[idx]=1; dfs(idx+1,avail-1); occ[idx]=0;
}
int main(int argc,char**argv){
    build_shapes();
    double tot_t = argc>1?atof(argv[1]):4.0;
    t0=now();
    int list[][2]={{3,5},{5,3},{4,4},{4,5},{5,4},{5,5},{4,6},{6,4},{5,6},{6,5},{6,6},{4,7},{7,4},
                   {5,7},{7,5},{6,7},{7,6},{7,7},{5,8},{8,5},{6,8},{8,6},{8,8},{3,7},{7,3},{3,6},{6,3},{3,4},{4,3}};
    int nl=sizeof(list)/sizeof(list[0]);
    for(int i=0;i<nl;i++){
        int w=list[i][0],h=list[i][1];
        if(!setup(w,h))continue;
        bestk=0;ck=0;nodes=0;ncap=2000000;
        dfs(0,w*h);
        printf("%dx%d : %d pieces, area %d, density %.3f%s\n",w,h,bestk,w*h,7.0*bestk/(w*h), (nodes>ncap)?" (capped)":"");
        fflush(stdout);
        if(now()-t0>tot_t*0.5)break;
    }
    return 0;
}
