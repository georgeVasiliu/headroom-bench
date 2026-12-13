#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

int sh[8][7][2]; int nsh=0;
int pc[MAXP][7]; int npc=0;
int cstart[NC+1], clist[7*MAXP];
int grid[NC];
int plist[400]; int ppos[MAXP]; int npieces=0;
int best=0;
int ht[1<<16]; int hnext[MAXP];

static int cmpc(const void*a,const void*b){
    const int* x=(const int*)a; const int* y=(const int*)b;
    if(x[0]!=y[0]) return x[0]-y[0];
    return x[1]-y[1];
}

void addshape(int cells[7][2]){
    int c[7][2];
    for(int i=0;i<7;i++){c[i][0]=cells[i][0];c[i][1]=cells[i][1];}
    qsort(c,7,sizeof(c[0]),cmpc);
    int mx=c[0][0], my=c[0][1];
    for(int i=1;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
    for(int s=0;s<nsh;s++){
        int eq=1;
        for(int i=0;i<7;i++) if(sh[s][i][0]!=c[i][0]||sh[s][i][1]!=c[i][1]){eq=0;break;}
        if(eq) return;
    }
    for(int i=0;i<7;i++){sh[nsh][i][0]=c[i][0];sh[nsh][i][1]=c[i][1];}
    nsh++;
}

void genshapes(void){
    int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,base,sizeof(base));
    for(int rot=0;rot<4;rot++){
        for(int mir=0;mir<2;mir++){
            int c[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(mir)x=-x; c[i][0]=x;c[i][1]=y;}
            addshape(c);
        }
        int nxt[7][2];
        for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
        memcpy(cur,nxt,sizeof(nxt));
    }
}

int addplacement(int cells[7]){
    int s[7]; memcpy(s,cells,7*sizeof(int));
    for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(s[j]<s[i]){int t=s[i];s[i]=s[j];s[j]=t;}
    unsigned h=2166136261u;
    for(int i=0;i<7;i++){ h^=(unsigned)s[i]; h*=16777619u; }
    h &= (1<<16)-1;
    for(int q=ht[h];q!=-1;q=hnext[q]){
        int eq=1;
        for(int i=0;i<7;i++) if(pc[q][i]!=s[i]){eq=0;break;}
        if(eq) return q;
    }
    memcpy(pc[npc],s,7*sizeof(int));
    hnext[npc]=ht[h]; ht[h]=npc;
    npc++;
    return -1;
}

void genplacements(void){
    for(int i=0;i<(1<<16);i++) ht[i]=-1;
    for(int s=0;s<nsh;s++){
        int w=0,h=0;
        for(int i=0;i<7;i++){ if(sh[s][i][0]+1>w)w=sh[s][i][0]+1; if(sh[s][i][1]+1>h)h=sh[s][i][1]+1; }
        for(int dx=0;dx+w<=N;dx++) for(int dy=0;dy+h<=N;dy++){
            int cells[7];
            for(int i=0;i<7;i++) cells[i]=(sh[s][i][1]+dy)*N+(sh[s][i][0]+dx);
            addplacement(cells);
        }
    }
    memset(cstart,0,sizeof(cstart));
    for(int p=0;p<npc;p++) for(int j=0;j<7;j++) cstart[pc[p][j]+1]++;
    for(int i=0;i<NC;i++) cstart[i+1]+=cstart[i];
    int *fill=malloc(sizeof(int)*NC); memset(fill,0,sizeof(int)*NC);
    for(int p=0;p<npc;p++) for(int j=0;j<7;j++){ int c=pc[p][j]; clist[cstart[c]+fill[c]++]=p; }
    free(fill);
    for(int p=0;p<npc;p++) ppos[p]=-1;
}

static inline void place(int p){
    for(int j=0;j<7;j++) grid[pc[p][j]]=p+1;
    ppos[p]=npieces; plist[npieces++]=p;
}
static inline void unplace(int p){
    for(int j=0;j<7;j++) grid[pc[p][j]]=0;
    int q=ppos[p]; npieces--; plist[q]=plist[npieces]; ppos[plist[q]]=q; ppos[p]=-1;
}
static inline int feas(int p){
    for(int j=0;j<7;j++) if(grid[pc[p][j]]) return 0;
    return 1;
}


int load(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return -1;
    char line[4096]; int cnt=0;
    while(fgets(line,sizeof(line),f)){
        int v[14]; int n=0; char*p=line;
        while(n<14){ while(*p==' '||*p=='\t')p++; if(*p=='\n'||*p=='\0'||*p=='\r') break; v[n]=(int)strtol(p,&p,10); n++; }
        if(n==0) continue;
        if(n!=14){ fclose(f); return -1; }
        int s[7]; int ok=1;
        for(int i=0;i<7;i++){ int x=v[2*i],y=v[2*i+1]; if(x<0||x>=N||y<0||y>=N){ok=0;break;} s[i]=y*N+x; }
        if(!ok){ fclose(f); return -1; }
        for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(s[j]<s[i]){int t=s[i];s[i]=s[j];s[j]=t;}
        unsigned h=2166136261u; for(int i=0;i<7;i++){h^=(unsigned)s[i];h*=16777619u;} h&=(1<<16)-1;
        int found=-1;
        for(int q=ht[h];q!=-1;q=hnext[q]){ int eq=1; for(int i=0;i<7;i++) if(pc[q][i]!=s[i]){eq=0;break;} if(eq){found=q;break;} }
        if(found<0||!feas(found)){ fclose(f); return -1; }
        place(found); cnt++;
    }
    fclose(f); return cnt;
}

int cand[64];
void greedyCells(int *cells,int n){
    for(int idx=0;idx<n;idx++){
        int c=cells[idx];
        if(grid[c]) continue;
        int nc=0;
        for(int k=cstart[c];k<cstart[c+1];k++){
            int p=clist[k];
            if(feas(p)){ if(nc<64) cand[nc]=p; nc++; }
        }
        if(nc){ int lim=nc<64?nc:64; int p=cand[rnd()%lim]; place(p); }
    }
}

/* ---------- window DFS ---------- */
int winCells[NC]; int nwin=0;
int dfsBest, dfsNodes, dfsSkipCap, dfsSkips;
int dfsArr[400], curArr[400];

void dfs(int pos,int added){
    if(added>dfsBest){ dfsBest=added; memcpy(dfsArr,curArr,sizeof(int)*added); }
    if(--dfsNodes<0) return;
    while(pos<nwin && grid[winCells[pos]]) pos++;
    if(pos>=nwin) return;
    int c=winCells[pos];
    int n=0; int cl[64];
    for(int k=cstart[c];k<cstart[c+1];k++){
        int p=clist[k];
        if(feas(p)){ if(n<64) cl[n]=p; n++; }
    }
    if(n>64) n=64;
    for(int i=n-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=cl[i];cl[i]=cl[j];cl[j]=t; }
    for(int i=0;i<n;i++){
        int p=cl[i];
        place(p); curArr[added]=p;
        dfs(pos+1,added+1);
        unplace(p);
        if(dfsNodes<0) return;
    }
    if(dfsSkips<dfsSkipCap){
        dfsSkips++;
        dfs(pos+1,added);
        dfsSkips--;
    }
}

void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<npieces;i++){
        int p=plist[i];
        for(int j=0;j<7;j++){ int c=pc[p][j]; fprintf(f,"%d %d ",c%N,c/N); }
        fputc('\n',f);
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):10.0;
    int budget = argc>2?atoi(argv[2]):3000;
    int wmin = argc>3?atoi(argv[3]):8;
    int wmax = argc>4?atoi(argv[4]):16;
    int skipcap = argc>5?atoi(argv[5]):8;
    unsigned seed = argc>6?(unsigned)atoi(argv[6]):12345u;
    rs ^= ((unsigned long long)seed*2654435761u)+1234567u;
    genshapes(); genplacements();
    fprintf(stderr,"shapes=%d placements=%d\n",nsh,npc);
    clock_t t0=clock();
    memset(grid,0,sizeof(grid)); npieces=0;
    for(int i=0;i<NC;i++) winCells[i]=i;
    if(load("/work/solution.txt")<0) greedyCells(winCells,NC);
    best=npieces;
    save("/work/solution.txt");
    fprintf(stderr,"init %d\n",npieces);
    long iters=0, improved=0;
    int allCells[NC]; for(int i=0;i<NC;i++) allCells[i]=i;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iters++;
        int w=wmin+(int)(rnd()%(unsigned)(wmax-wmin+1));
        int h=wmin+(int)(rnd()%(unsigned)(wmax-wmin+1));
        int x0,y0;
        if((rnd()&1) && npieces*7<NC){
            /* centre on a random hole */
            int tries=0,c=-1;
            while(tries<50){ int q=(int)(rnd()%(unsigned)NC); if(!grid[q]){c=q;break;} tries++; }
            if(c<0){ x0=(int)(rnd()%(unsigned)(N-w+1)); y0=(int)(rnd()%(unsigned)(N-h+1)); }
            else { x0=(c%N)-w/2; y0=(c/N)-h/2;
                   if(x0<0)x0=0; if(y0<0)y0=0; if(x0+w>N)x0=N-w; if(y0+h>N)y0=N-h; }
        } else {
            x0=(int)(rnd()%(unsigned)(N-w+1)); y0=(int)(rnd()%(unsigned)(N-h+1));
        }
        int removed[400]; int nrem=0;
        for(int i=npieces-1;i>=0;i--){
            int p=plist[i]; int hit=0;
            for(int j=0;j<7;j++){ int c=pc[p][j]; int x=c%N,y=c/N; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;} }
            if(hit){ removed[nrem++]=p; unplace(p); }
        }
        nwin=0;
        for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++) winCells[nwin++]=y*N+x;
        dfsBest=0; dfsNodes=budget; dfsSkipCap=skipcap; dfsSkips=0;
        dfs(0,0);
        if(dfsBest>=nrem){
            for(int i=0;i<dfsBest;i++) place(dfsArr[i]);
            if(dfsBest>nrem) improved++;
        } else {
            for(int i=0;i<nrem;i++) place(removed[i]);
        }
        if(npieces>best){ best=npieces; save("/work/solution.txt");
            fprintf(stderr,"it %ld best %d t=%.2f\n",iters,best,(double)(clock()-t0)/CLOCKS_PER_SEC);
        }
    }
    fprintf(stderr,"final %d iters=%ld improved=%ld\n",npieces,iters,improved);
    save("/work/solution.txt");
    return 0;
}
