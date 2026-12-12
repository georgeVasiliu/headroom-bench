#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int SH[8][7][2]; static int nsh;
#define MAXCELL 3000
#define MAXPL 20000
static int W,H;
static int pc[MAXPL][7]; static int np;
static int pstart[MAXCELL+1], plist[MAXPL*7];
static char occ[MAXCELL];
static int chosen[MAXPL]; static int nch;
static long nodes=0, ncap=0; static double t0,tl; static int found=0;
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
    W=w;H=h;
    np=0;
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
    int tot=W*H;
    int cnt[MAXCELL]; memset(cnt,0,sizeof(int)*tot);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cnt[pc[p][i]]++;
    int s=0;
    for(int c=0;c<tot;c++){pstart[c]=s;s+=cnt[c];}
    pstart[tot]=s;
    int fill[MAXCELL]; memcpy(fill,pstart,sizeof(int)*tot);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)plist[fill[pc[p][i]]++]=p;
    memset(occ,0,tot);
    return 1;
}

static void dfs(int idx){
    if(found) return;
    if((++nodes & 8191)==0){ if(now()-t0>tl || nodes>ncap) { return; } }
    int tot=W*H;
    while(idx<tot && occ[idx]) idx++;
    if(idx>=tot){ found=1; return; }
    for(int k=pstart[idx];k<pstart[idx+1];k++){
        int p=plist[k]; int ok=1;
        for(int j=0;j<7;j++) if(occ[pc[p][j]]){ok=0;break;}
        if(!ok)continue;
        for(int j=0;j<7;j++) occ[pc[p][j]]=1;
        chosen[nch++]=p;
        dfs(idx+1);
        nch--;
        for(int j=0;j<7;j++) occ[pc[p][j]]=0;
        if(found) return;
        if(now()-t0>tl || nodes>ncap) return;
    }
}

int main(int argc,char**argv){
    build_shapes();
    t0=now(); tl=argc>1?atof(argv[1]):3.0; ncap=argc>2?atol(argv[2]):5000000;
    int list[][2]={{47,7},{7,47},{47,14},{14,47},{47,21},{21,47},{47,28},{28,47},
                   {47,35},{35,47},{47,42},{42,47},{28,7},{21,7},{42,7},{14,7},{35,7},
                   {7,14},{7,21},{7,28},{7,35},{7,42},{4,47},{47,4},{11,7},{7,11},{13,7},{7,13}};
    int nlist=sizeof(list)/sizeof(list[0]);
    for(int i=0;i<nlist;i++){
        int w=list[i][0],h=list[i][1];
        if((long long)w*h%7) continue;
        if(!setup(w,h)){printf("%dx%d setupfail\n",w,h);continue;}
        found=0; nch=0; nodes=0;
        double st=now();
        dfs(0);
        printf("%dx%d : %s  nodes=%ld t=%.2f\n",w,h,found?"TILED":"no",nodes,now()-st);
        fflush(stdout);
        if(found){
            FILE*f=fopen("/work/w/rect_tiling.txt","w");
            fprintf(f,"%d %d\n",w,h);
            for(int i=0;i<nch;i++)
                for(int j=0;j<7;j++) fprintf(f,"%d %d%s",pc[chosen[i]][j]%W,pc[chosen[i]][j]/W,j==6?"\n":" ");
            fclose(f);
            printf("saved tiling of %dx%d\n",w,h);
            break;
        }
        if(now()-t0>tl*1.5) { printf("time out, stopping\n"); break; }
    }
    return 0;
}
