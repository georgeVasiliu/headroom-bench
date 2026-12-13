#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int sh[8][7][2]; static int nsh; static int shw[8],shh[8];
static int pc[MAXP][7]; static int np=0;
static int idtab[8][N][N];
static int cstart[NC+1]; static int *clist;
static int occ[NC]; static int active[MAXP]; static int count=0;
static int uncl[NC],uncpos[NC],uncn=0;
static int stamp[MAXP]; static int sv=0;
static int bestcnt=-1; static int bestlist[MAXP][7][2]; static int bestn=0;
static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void sortn(int c[7][2]){
    int i,j; int mx=999,my=999;
    for(i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
    for(i=0;i<7;i++) for(j=i+1;j<7;j++)
        if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
            int a=c[i][0],b=c[i][1]; c[i][0]=c[j][0]; c[i][1]=c[j][1]; c[j][0]=a; c[j][1]=b; }
}
static int same7(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1; }

static void build_shapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2],tmp[7][2],i,k; nsh=0;
    memcpy(cur,base,sizeof(base));
    for(int r=0;r<4;r++){
        for(int refl=0;refl<2;refl++){
            for(i=0;i<7;i++){ tmp[i][0]= refl? -cur[i][0] : cur[i][0]; tmp[i][1]=cur[i][1]; }
            sortn(tmp);
            int found=0;
            for(k=0;k<nsh;k++) if(same7(sh[k],tmp)){ found=1; break; }
            if(!found){ memcpy(sh[nsh],tmp,sizeof(tmp)); nsh++; }
        }
        for(i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; cur[i][0]=y; cur[i][1]=-x; }
    }
    for(k=0;k<nsh;k++){ int mx=0,my=0;
        for(i=0;i<7;i++){ if(sh[k][i][0]>mx)mx=sh[k][i][0]; if(sh[k][i][1]>my)my=sh[k][i][1]; }
        shw[k]=mx+1; shh[k]=my+1; }
}
static void save(const char*fn){
    FILE*f=fopen(fn,"w"); if(!f) return;
    for(int i=0;i<bestn;i++) for(int j=0;j<7;j++)
        fprintf(f,"%d %d%s",bestlist[i][j][0],bestlist[i][j][1], j==6?"\n":" ");
    fclose(f);
}
static void snap(void){
    bestn=0;
    for(int p=0;p<np;p++) if(active[p]){ for(int k=0;k<7;k++){ bestlist[bestn][k][0]=pc[p][k]%N; bestlist[bestn][k][1]=pc[p][k]/N; } bestn++; }
}

int main(int argc,char**argv){
    double TL = argc>1? atof(argv[1]) : 30.0;
    if(argc>2) rs=atoll(argv[2]);
    double t0=now();
    build_shapes();
    fprintf(stderr,"shapes=%d\n",nsh);
    memset(idtab,-1,sizeof(idtab)); np=0;
    for(int k=0;k<nsh;k++)
        for(int ox=0;ox+shw[k]<=N;ox++) for(int oy=0;oy+shh[k]<=N;oy++){
            int id=np++;
            for(int i=0;i<7;i++) pc[id][i]=(oy+sh[k][i][1])*N+ox+sh[k][i][0];
            idtab[k][ox][oy]=id;
        }
    fprintf(stderr,"placements=%d\n",np);
    clist=malloc(sizeof(int)*7*np+64);
    memset(cstart,0,sizeof(cstart));
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) cstart[pc[p][i]+1]++;
    for(int c=0;c<NC;c++) cstart[c+1]+=cstart[c];
    int *fl=malloc(sizeof(int)*NC); memcpy(fl,cstart,sizeof(int)*NC);
    for(int p=0;p<np;p++) for(int i=0;i<7;i++) clist[fl[pc[p][i]]++]=p;
    free(fl);

    /* pattern: 14 pieces mod (14,7) */
    int pat[64][7][2]; int npat=0; char line[4096];
    FILE*fp=fopen("/work/c/pat.txt","r"); if(!fp){ fprintf(stderr,"no pat\n"); return 1; }
    while(fgets(line,sizeof line,fp)){
        int v[14],m=0; char*p=line;
        while(m<14){ int r=sscanf(p,"%d",&v[m]); if(r!=1) break; m++; while(*p==' ')p++; while(*p&&*p!=' ')p++; }
        if(m<14) continue;
        for(int i=0;i<7;i++){ pat[npat][i][0]=v[2*i]; pat[npat][i][1]=v[2*i+1]; }
        npat++;
    }
    fclose(fp);
    fprintf(stderr,"pat=%d\n",npat);
    int bk[64],bx[64],by[64];
    for(int q=0;q<npat;q++){
        int ok=0;
        for(int k=0;k<nsh&&!ok;k++) for(int ox=0;ox<14&&!ok;ox++) for(int oy=0;oy<7&&!ok;oy++){
            int used[7]={0,0,0,0,0,0,0},good=1;
            for(int i=0;i<7;i++){
                int X=(ox+sh[k][i][0])%14, Y=(oy+sh[k][i][1])%7, hit=0;
                for(int j=0;j<7;j++) if(!used[j]&&pat[q][j][0]==X&&pat[q][j][1]==Y){ used[j]=1; hit=1; break; }
                if(!hit){ good=0; break; }
            }
            if(good){ bk[q]=k; bx[q]=ox; by[q]=oy; ok=1; }
        }
        if(!ok){ fprintf(stderr,"lift fail %d\n",q); return 1; }
    }

    int bestoff=-1,bestoffcnt=-1;
    for(int a=0;a<14;a++) for(int b=0;b<7;b++){
        int cnt=0;
        for(int q=0;q<npat;q++) for(int i=-6;i<=8;i++) for(int j=-4;j<=8;j++){
            int X0=a+14*i, Y0=b+7*j, mnx=999,mxx=-1,mny=999,mxy=-1;
            for(int k=0;k<7;k++){
                int X=X0+bx[q]+sh[bk[q]][k][0], Y=Y0+by[q]+sh[bk[q]][k][1];
                if(X<mnx)mnx=X; if(X>mxx)mxx=X; if(Y<mny)mny=Y; if(Y>mxy)mxy=Y;
            }
            if(mnx>=0&&mny>=0&&mxx<N&&mxy<N) cnt++;
        }
        if(cnt>bestoffcnt){ bestoffcnt=cnt; bestoff=a*7+b; }
    }
    fprintf(stderr,"clip best=%d off=%d\n",bestoffcnt,bestoff);

    memset(occ,-1,sizeof(occ)); memset(active,0,sizeof(active)); count=0;
    {
        int a=bestoff/7,b=bestoff%7;
        for(int q=0;q<npat;q++) for(int i=-6;i<=8;i++) for(int j=-4;j<=8;j++){
            int X0=a+14*i, Y0=b+7*j, mnx=999,mxx=-1,mny=999,mxy=-1;
            for(int k=0;k<7;k++){
                int X=X0+bx[q]+sh[bk[q]][k][0], Y=Y0+by[q]+sh[bk[q]][k][1];
                if(X<mnx)mnx=X; if(X>mxx)mxx=X; if(Y<mny)mny=Y; if(Y>mxy)mxy=Y;
            }
            if(!(mnx>=0&&mny>=0&&mxx<N&&mxy<N)) continue;
            int pid=idtab[bk[q]][X0+bx[q]][Y0+by[q]];
            if(pid<0||active[pid]) continue;
            active[pid]=1; count++;
            for(int k=0;k<7;k++) occ[pc[pid][k]]=pid;
        }
    }
    uncn=0; for(int c=0;c<NC;c++) if(occ[c]<0){ uncpos[c]=uncn; uncl[uncn++]=c; }
    fprintf(stderr,"init=%d unc=%d\n",count,uncn);
    { int cov=0; for(int c=0;c<NC;c++) if(occ[c]>=0) cov++; int bad=0; for(int p=0;p<np;p++) if(active[p]){ for(int k=0;k<7;k++) if(occ[pc[p][k]]!=p) bad++; } fprintf(stderr,"DBG init count=%d uncn=%d cov=%d bad=%d\n",count,uncn,cov,bad); }
    bestcnt=count; snap(); save("/work/solution.txt");

    long long iters=0; int conf[64];
    static int bestocc[NC]; static int bestact[MAXP];
    memcpy(bestocc,occ,sizeof(int)*NC); memcpy(bestact,active,sizeof(int)*MAXP);
    long long lastimp=0;
    while(now()-t0<=TL){
        if(uncn==0) break;
        iters++;
        if(iters-lastimp>400000){
            for(int tr=0;tr<80;tr++){ int cc=rndi(NC); int q=occ[cc]; if(q>=0){
                for(int k=0;k<7;k++){ int c2=pc[q][k]; occ[c2]=-1; uncpos[c2]=uncn; uncl[uncn++]=c2; }
                active[q]=0; count--; break; } }
            lastimp=iters;
        }
        int c=-1,bmin=9999;
        for(int s2=0;s2<4;s2++){
            int cc=uncl[rndi(uncn)];
            int mn=9999;
            for(int t2=cstart[cc];t2<cstart[cc+1];t2++){
                int p=clist[t2]; sv++; int ncf=0;
                for(int k=0;k<7;k++){ int q=occ[pc[p][k]]; if(q>=0&&stamp[q]!=sv){ stamp[q]=sv; ncf++; } }
                if(ncf<mn){ mn=ncf; if(mn==0) break; }
            }
            if(mn<bmin){ bmin=mn; c=cc; if(bmin==0) break; }
        }
        if(c<0||bmin>1) continue;
        int bc=9999,bpid=-1,nb=0,cand[600],ncd=0;
        for(int t2=cstart[c];t2<cstart[c+1];t2++){
            int p=clist[t2]; sv++; int ncf=0;
            for(int k=0;k<7;k++){ int q=occ[pc[p][k]]; if(q>=0&&stamp[q]!=sv){ stamp[q]=sv; ncf++; } }
            if(ncd<600) cand[ncd++]=p;
            if(ncf<bc){ bc=ncf; bpid=p; nb=1; }
            else if(ncf==bc){ nb++; if(rndi(nb)==0) bpid=p; }
        }
        if(bpid<0) continue;
        int ch=bpid;
        if((rnd()%400)<3 && ncd>0) ch=cand[rndi(ncd)];
        sv++; int ncf=0;
        for(int k=0;k<7;k++){ int q=occ[pc[ch][k]]; if(q>=0&&stamp[q]!=sv){ stamp[q]=sv; conf[ncf++]=q; } }
        if(ncf>1 && (rnd()%200)!=0) continue;
        for(int i2=0;i2<ncf;i2++){ int q=conf[i2];
            for(int k=0;k<7;k++){ int cc=pc[q][k]; occ[cc]=-1; uncpos[cc]=uncn; uncl[uncn++]=cc; }
            active[q]=0; count--; }
        for(int k=0;k<7;k++){ int cc=pc[ch][k]; if(occ[cc]<0){ int ii=uncpos[cc]; int last=uncl[--uncn]; uncl[ii]=last; uncpos[last]=ii; } }
        for(int k=0;k<7;k++) occ[pc[ch][k]]=ch;
        active[ch]=1; count++;
        if(count>bestcnt){
            bestcnt=count; lastimp=iters;
            memcpy(bestocc,occ,sizeof(int)*NC); memcpy(bestact,active,sizeof(int)*MAXP);
            fprintf(stderr,"t=%.1f it=%.2fM best=%d unc=%d\n",now()-t0,iters/1e6,bestcnt,uncn);
        }
    }
    memcpy(occ,bestocc,sizeof(int)*NC); memcpy(active,bestact,sizeof(int)*MAXP); count=bestcnt;
    fprintf(stderr,"final best=%d iters=%lld\n",bestcnt,iters);
    snap(); save("/work/solution.txt");
    return 0;
}
