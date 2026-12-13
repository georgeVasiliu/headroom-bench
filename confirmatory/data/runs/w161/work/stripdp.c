#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define MAXH 9
#define INF 1000000

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
static int shapes[8][7][2]; static int nshapes=0;

typedef struct { int m0,m1,m2,m3; int cx[7],cy[7]; } PL;
static PL *pls; static int npls;
static int first_at[W+2];
static int H, full;

static unsigned long long *mkey; static int *mval,*mopt; static int memomask,memocount;
typedef struct { int c,bestval,bestopt,optcount; } Ctx;
static int ss[64]; static int ssn;
static int recon_mode, recon_target, recon_done;
static int recon_pl[64], recon_n, recon_b2, recon_d2, recon_e;
static long callcnt; static int abortH;

static void addshape(int p[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(p[i][0]<mx)mx=p[i][0];if(p[i][1]<my)my=p[i][1];}
 for(int i=0;i<7;i++){shapes[nshapes][i][0]=p[i][0]-mx;shapes[nshapes][i][1]=p[i][1]-my;}nshapes++;}
static int hasShape(int p[7][2]){int mx=99,my=99;for(int i=0;i<7;i++){if(p[i][0]<mx)mx=p[i][0];if(p[i][1]<my)my=p[i][1];}
 for(int s=0;s<nshapes;s++){int c=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(shapes[s][j][0]==p[i][0]-mx&&shapes[s][j][1]==p[i][1]-my)c++;if(c==7)return 1;}return 0;}
static void buildShapes(){int c7[7][2];for(int i=0;i<7;i++){c7[i][0]=PX[i];c7[i][1]=PY[i];}
 for(int r=0;r<4;r++){int t[7][2];for(int i=0;i<7;i++){t[i][0]=c7[i][1];t[i][1]=-c7[i][0];}
  for(int i=0;i<7;i++){c7[i][0]=t[i][0];c7[i][1]=t[i][1];}
  if(!hasShape(c7))addshape(c7);
  int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c7[i][0];m[i][1]=c7[i][1];}
  if(!hasShape(m))addshape(m);}}

static inline unsigned hsh(unsigned long long k){k^=k>>33;k*=0xff51afd7ed558ccdULL;k^=k>>33;return (unsigned)k;}

static void sub(Ctx*ctx,int rem,int b2,int d2,int e,int cnt);
static clock_t hstart;
static int f(int c,int a,int b,int d){
    if(c==W) return (a|b|d)? -INF : 0;
    unsigned long long key=((((unsigned long long)c*4096+a)*4096+b)*4096+d)+1;
    unsigned idx=hsh(key)&memomask;
    while(mkey[idx]){
        if(mkey[idx]==key) return mval[idx];
        idx=(idx+1)&memomask;
    }
    if(++callcnt>100000){ callcnt=0; if(clock()-hstart>CLOCKS_PER_SEC*7 || memocount>1900000) abortH=1; }
    if(abortH) return -INF;
    Ctx ctx; ctx.c=c; ctx.bestval=-INF; ctx.bestopt=-1; ctx.optcount=0; ssn=0;
    sub(&ctx, full^a, b, d, 0, 0);
    mkey[idx]=key; mval[idx]=ctx.bestval; mopt[idx]=ctx.bestopt; memocount++;
    return ctx.bestval;
}

void sub(Ctx*ctx,int rem,int b2,int d2,int e,int cnt){
    if(rem==0){
        int v=cnt+f(ctx->c+1,b2,d2,e);
        if(v>ctx->bestval){ ctx->bestval=v; ctx->bestopt=ctx->optcount; }
        if(recon_mode && ctx->optcount==recon_target && !recon_done){
            recon_done=1; recon_n=ssn; for(int i=0;i<ssn;i++) recon_pl[i]=ss[i];
            recon_b2=b2; recon_d2=d2; recon_e=e;
        }
        ctx->optcount++;
        return;
    }
    int low=rem&(-rem);
    for(int i=first_at[ctx->c];i<first_at[ctx->c+1];i++){
        PL*p=&pls[i];
        if((p->m0&low) && ((p->m0&rem)==p->m0) && !(p->m1&b2) && !(p->m2&d2) && !(p->m3&e)){
            ss[ssn++]=i;
            sub(ctx,rem^p->m0, b2|p->m1, d2|p->m2, e|p->m3, cnt+1);
            ssn--;
        }
    }
    sub(ctx,rem^low, b2,d2,e,cnt);
}

static int setup(int h){
    H=h; full=(1<<H)-1;
    if(pls){free(pls);pls=NULL;}
    npls=0;
    int cap=8*W*H+100;
    pls=malloc(sizeof(PL)*cap);
    for(int dx=0;dx<W;dx++){
        first_at[dx]=npls;
        for(int s=0;s<nshapes;s++){
            int w=0,hh=0;
            for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>hh)hh=shapes[s][i][1];}
            if(dx+w>=W) continue;
            for(int dy=0;dy+hh<H;dy++){
                PL*p=&pls[npls]; p->m0=p->m1=p->m2=p->m3=0;
                for(int i=0;i<7;i++){int x=shapes[s][i][0],y=shapes[s][i][1]+dy;
                    p->cx[i]=x+dx; p->cy[i]=y;
                    int m=1<<y;
                    if(x==0)p->m0|=m; else if(x==1)p->m1|=m; else if(x==2)p->m2|=m; else p->m3|=m; }
                npls++;
            }
        }
    }
    first_at[W]=npls;
    if(mkey){free(mkey);free(mval);free(mopt);}
    int sz=1<<21; memomask=sz-1;
    mkey=calloc(sz,sizeof(unsigned long long)); mval=malloc(sz*sizeof(int)); mopt=malloc(sz*sizeof(int));
    memocount=0; callcnt=0; abortH=0; hstart=clock();
    return 0;
}

int main(int argc,char**argv){
    buildShapes();
    int v[MAXH+1]; memset(v,0,sizeof(v));
    for(int h=3;h<=MAXH;h++){
        setup(h);
        int r=f(0,0,0,0);
        if(abortH){ v[h]=-1000000; printf("H=%d ABORT\n",h); }
        else { v[h]=r; printf("H=%d val=%d states=%d\n",h,r,memocount); }
        fflush(stdout);
    }
    /* best partition of 47 rows */
    int best[W+1]; int pick[W+1];
    for(int n=0;n<=W;n++){best[n]=(n==0)?0:-1000000;pick[n]=0;}
    for(int n=1;n<=W;n++){
        for(int h=3;h<=MAXH&&h<=n;h++){
            if(v[h]<-1000) continue;
            if(best[n-h]<-1000) continue;
            if(best[n-h]+v[h]>best[n]){best[n]=best[n-h]+v[h];pick[n]=h;}
        }
    }
    printf("BEST total=%d\n",best[W]);
    /* reconstruct partition */
    int parts[64],np=0,rem=W;
    while(rem>0){ int h=pick[rem]; if(h==0){printf("no partition!\n");return 1;} parts[np++]=h; rem-=h; }
    FILE*out=fopen("solution.txt","w");
    int yoff=0,total=0;
    for(int i=0;i<np;i++){
        int h=parts[i];
        setup(h);
        int r=f(0,0,0,0);
        if(r<0){ printf("recon fail h=%d\n",h); return 1; }
        int c=0,a=0,b=0,d=0;
        while(c<W){
            unsigned long long key=((((unsigned long long)c*4096+a)*4096+b)*4096+d)+1;
            unsigned idx=hsh(key)&memomask;
            while(mkey[idx]!=key) idx=(idx+1)&memomask;
            int opt=mopt[idx];
            recon_mode=1; recon_target=opt; recon_done=0; recon_n=0; ssn=0;
            Ctx ctx; ctx.c=c; ctx.bestval=-INF; ctx.bestopt=-1; ctx.optcount=0;
            sub(&ctx,full^a,b,d,0,0);
            recon_mode=0;
            if(!recon_done){ printf("recon miss c=%d\n",c); return 1; }
            for(int k=0;k<recon_n;k++){
                PL*p=&pls[recon_pl[k]];
                for(int j=0;j<7;j++) fprintf(out,"%d %d ",p->cx[j],p->cy[j]+yoff);
                fprintf(out,"\n");
                total++;
            }
            a=recon_b2; b=recon_d2; d=recon_e; c++;
        }
        yoff+=h;
    }
    fclose(out);
    printf("TOTAL pieces=%d yoff=%d\n",total,yoff);
    return 0;
}
