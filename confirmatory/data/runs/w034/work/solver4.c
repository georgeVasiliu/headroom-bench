#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>

#define N 47
#define NC 2209
#define MAXROWS 20000
#define MAXNODES (MAXROWS*7+NC+10)

int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int ori[8][7][2]; int nori=0;
int rowcells[MAXROWS][7]; int nrows=0;
int firstnode[MAXROWS];

int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROW[MAXNODES];
int colsize[NC+1];
int nodecnt, root;
int holes_max=4;
long long nodes_visited, node_limit;
double t_start, t_limit;
int timed_out;
int solrows[400]; int nsol;
int solfound;
int outrows[400];
int maxdepth_reached=0;

void add_orientation(int c[7][2]){
    int minx=99,miny=99,i,j;
    for(i=0;i<7;i++){ if(c[i][0]<minx)minx=c[i][0]; if(c[i][1]<miny)miny=c[i][1]; }
    int t[7][2];
    for(i=0;i<7;i++){t[i][0]=c[i][0]-minx;t[i][1]=c[i][1]-miny;}
    for(i=0;i<7;i++)for(j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
    for(i=0;i<nori;i++){
        int same=1;
        for(j=0;j<7;j++) if(ori[i][j][0]!=t[j][0]||ori[i][j][1]!=t[j][1]){same=0;break;}
        if(same)return;
    }
    for(i=0;i<7;i++){ori[nori][i][0]=t[i][0];ori[nori][i][1]=t[i][1];}
    nori++;
}
void gen_orientations(){
    int cur[7][2],tmp[7][2],i,r;
    for(i=0;i<7;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
    for(r=0;r<4;r++){
        for(i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        add_orientation(cur);
        for(i=0;i<7;i++){tmp[i][0]=-cur[i][0];tmp[i][1]=cur[i][1];}
        add_orientation(tmp);
    }
}
void build_rows(){
    nrows=0;
    int o,ox,oy,i;
    for(o=0;o<nori;o++){
        int w=0,h=0;
        for(i=0;i<7;i++){if(ori[o][i][0]+1>w)w=ori[o][i][0]+1;if(ori[o][i][1]+1>h)h=ori[o][i][1]+1;}
        for(oy=0;oy+h<=N;oy++)for(ox=0;ox+w<=N;ox++){
            for(i=0;i<7;i++){
                int x=ox+ori[o][i][0], y=oy+ori[o][i][1];
                rowcells[nrows][i]=y*N+x;
            }
            nrows++;
        }
    }
}
void build_dlx(){
    int i,j;
    root=0;
    L[root]=root;R[root]=root;U[root]=root;D[root]=root;
    for(i=1;i<=NC;i++){
        colsize[i]=0;
        L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;
        COL[i]=i;ROW[i]=-1;
    }
    L[1]=root;R[root]=1;R[NC]=root;L[root]=NC;
    nodecnt=NC+1;
    for(i=0;i<nrows;i++){
        int first=-1,prev=-1;
        for(j=0;j<7;j++){
            int c=rowcells[i][j]+1;
            int id=nodecnt++;
            COL[id]=c;ROW[id]=i;
            U[id]=U[c];D[id]=c;D[U[c]]=id;U[c]=id;
            colsize[c]++;
            if(first<0){first=id;}
            if(prev>=0){R[prev]=id;L[id]=prev;}
            prev=id;
        }
        R[prev]=first;L[first]=prev;
        firstnode[i]=first;
    }
}
void cover(int c){
    int i,j;
    L[R[c]]=L[c];R[L[c]]=R[c];
    for(i=D[c];i!=c;i=D[i]){
        for(j=R[i];j!=i;j=R[j]){
            U[D[j]]=U[j];D[U[j]]=D[j];
            colsize[COL[j]]--;
        }
    }
}
void uncover(int c){
    int i,j;
    for(i=U[c];i!=c;i=U[i]){
        for(j=L[i];j!=i;j=L[j]){
            colsize[COL[j]]++;
            U[D[j]]=j;D[U[j]]=j;
        }
    }
    L[R[c]]=c;R[L[c]]=c;
}
int choose_column(){
    int c,best=-1,bestn=1<<30,count=0,chosen=-1;
    for(c=R[root];c!=root;c=R[c]){
        int s=colsize[c];
        if(s<bestn){bestn=s;chosen=c;count=1;}
        else if(s==bestn){count++; if((rand()%count)==0)chosen=c;}
    }
    (void)best;
    return chosen;
}
int search(int depth,int holes){
    if(timed_out) return 0;
    if(((++nodes_visited)&4095)==0){
        double el=((double)clock()-t_start)/CLOCKS_PER_SEC;
        if(el>t_limit || nodes_visited>node_limit){timed_out=1;return 0;}
    }
    if(depth>maxdepth_reached) maxdepth_reached=depth;
    if(depth>316){fprintf(stderr,"BAD depth %d holes %d rem?\n",depth,holes);exit(2);}
    if(R[root]==root){
        if(holes==holes_max){
            nsol=depth;
            for(int i=0;i<depth;i++) outrows[i]=solrows[i];
            return 1;
        }
        return 0;
    }
    int rem=0; for(int c=R[root];c!=root;c=R[c]) rem++;
    if(rem != NC - 7*depth - holes){fprintf(stderr,"MISMATCH depth %d holes %d rem %d expected %d\n",depth,holes,rem,NC-7*depth-holes);exit(3);}
    if(holes + (rem%7) > holes_max) return 0;
    int c=choose_column();
    if(c<0) return 0;
    /* collect rows */
    static int rws[5000]; int nr=0;
    for(int i=D[c];i!=c;i=D[i]) rws[nr++]=ROW[i];
    for(int i=nr-1;i>0;i--){int j=rand()%(i+1);int t=rws[i];rws[i]=rws[j];rws[j]=t;}
    for(int k=0;k<nr;k++){
        int rr=rws[k];
        int id=firstnode[rr];
        /* cover row rr */
        /* place nodes of row: traverse circular row */
        int j;
        solrows[depth]=rr;
        for(j=id;;j=R[j]){ cover(COL[j]); if(R[j]==id) break; }
        if(search(depth+1,holes)) return 1;
        for(j=L[id];;j=L[j]){ uncover(COL[j]); if(L[j]==id) break; }
    }
    /* hole branch: cover column c alone */
    if(holes<holes_max){
        cover(c);
        if(search(depth,holes+1)) return 1;
        uncover(c);
    }
    return 0;
}
int main(int argc,char**argv){
    gen_orientations();
    build_rows();
    fprintf(stderr,"orientations %d rows %d\n",nori,nrows);
    int maxtime = argc>1?atoi(argv[1]):30;
    int seed0 = argc>2?atoi(argv[2]):1;
    if(argc>3) holes_max=atoi(argv[3]);
    fprintf(stderr,"holes_max %d\n",holes_max);
    int attempts=0;
    double global_start=((double)clock())/CLOCKS_PER_SEC;
    for(int seed=seed0;;seed++){
        if(((double)clock()-global_start)/CLOCKS_PER_SEC > maxtime) break;
        srand(seed);
        build_dlx();
        nodes_visited=0; timed_out=0;
        t_start=((double)clock())/CLOCKS_PER_SEC;
        t_limit = maxtime - ((double)clock()-global_start)/CLOCKS_PER_SEC;
        if(t_limit<0.1) break;
        node_limit = 20000000LL;
        solfound=search(0,0);
        attempts++;
        if(solfound){
            fprintf(stderr,"FOUND seed %d attempts %d nodes %lld\n",seed,attempts,nodes_visited);
            /* write solution */
            FILE*f=fopen("solution_c.txt","w");
            for(int i=0;i<nsol;i++){
                int rr=outrows[i];
                for(int j=0;j<7;j++){
                    int cell=rowcells[rr][j];
                    int x=cell%N,y=cell/N;
                    fprintf(f,"%d %d ",x,y);
                }
                fprintf(f,"\n");
            }
            fclose(f);
            printf("SCORE %d\n",nsol);
            return 0;
        }
        fprintf(stderr,"attempt seed %d nodes %lld maxdepth %d\n",seed,nodes_visited,maxdepth_reached);
        maxdepth_reached=0;
    }
    printf("NONE\n");
    return 1;
}
