#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define R 31
#define K 16
#define NT 560

static int A[4][2] = {{1,0},{0,1},{1,1},{1,2}};
static int ct[4][3], crel[4][3];
static int M[R][K];
static int tcol[NT][3];

static unsigned long long rs = 1234567ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static int scoreM(int nrows){
    int tot=0;
    for(int t=0;t<NT;t++){
        int a=tcol[t][0],b=tcol[t][1],c=tcol[t][2];
        int seen[27]; memset(seen,0,sizeof(seen));
        for(int r=0;r<nrows;r++) seen[9*M[r][a]+3*M[r][b]+M[r][c]]=1;
        for(int v=0;v<27;v++) tot+=seen[v];
    }
    return tot;
}

int main(void){
    int i,j,l,t;
    t=0;
    for(i=0;i<K;i++)for(j=i+1;j<K;j++)for(l=j+1;l<K;l++){tcol[t][0]=i;tcol[t][1]=j;tcol[t][2]=l;t++;}
    /* class triples */
    int nct=0;
    for(int p=0;p<4;p++)for(int q=p+1;q<4;q++)for(int r=q+1;r<4;r++){ct[nct][0]=p;ct[nct][1]=q;ct[nct][2]=r;nct++;}
    for(int k=0;k<nct;k++){
        int found=0;
        for(int a=0;a<3&&!found;a++)for(int b=0;b<3&&!found;b++)for(int c=0;c<3&&!found;c++){
            if(a==0&&b==0&&c==0) continue;
            int s0=(a*A[ct[k][0]][0]+b*A[ct[k][1]][0]+c*A[ct[k][2]][0])%3;
            int s1=(a*A[ct[k][0]][1]+b*A[ct[k][1]][1]+c*A[ct[k][2]][1])%3;
            if(s0==0&&s1==0){crel[k][0]=a;crel[k][1]=b;crel[k][2]=c;found=1;}
        }
        if(!found){printf("no relation!\n");return 1;}
    }
    printf("relations:\n");
    for(int k=0;k<nct;k++) printf("  (%d,%d,%d) -> %d %d %d\n",ct[k][0],ct[k][1],ct[k][2],crel[k][0],crel[k][1],crel[k][2]);

    /* enumerate lambda multisets: 15 per class */
    static int ms[15][4]; int nm=0;
    for(int a=0;a<3;a++)for(int b=a;b<3;b++)for(int c=b;c<3;c++)for(int d=c;d<3;d++){ms[nm][0]=a;ms[nm][1]=b;ms[nm][2]=c;ms[nm][3]=d;nm++;}
    printf("multisets %d\n",nm);

    /* evaluate violations for each combo */
    typedef struct { int v; int m[4]; } Cand;
    static Cand cand[15*15*15*15];
    int nc=0;
    for(int a=0;a<nm;a++)for(int b=0;b<nm;b++)for(int c=0;c<nm;c++)for(int d=0;d<nm;d++){
        int mul[4][4]; memcpy(mul[0],ms[a],sizeof(ms[a])); memcpy(mul[1],ms[b],sizeof(ms[b]));
        memcpy(mul[2],ms[c],sizeof(ms[c])); memcpy(mul[3],ms[d],sizeof(ms[d]));
        int v=0;
        for(int k=0;k<nct;k++){
            for(int p=0;p<4;p++)for(int q=0;q<4;q++)for(int r=0;r<4;r++){
                int s=crel[k][0]*mul[ct[k][0]][p]+crel[k][1]*mul[ct[k][1]][q]+crel[k][2]*mul[ct[k][2]][r];
                s%=3; if(s<0)s+=3;
                if(s==0) v++;
            }
        }
        cand[nc].v=v; cand[nc].m[0]=a;cand[nc].m[1]=b;cand[nc].m[2]=c;cand[nc].m[3]=d; nc++;
    }
    /* find min violation */
    int minv=1000000;
    for(int x=0;x<nc;x++) if(cand[x].v<minv) minv=cand[x].v;
    printf("min violations %d (of 544)\n",minv);
    int cntmin=0; for(int x=0;x<nc;x++) if(cand[x].v==minv) cntmin++;
    printf("count at min %d\n",cntmin);

    /* for top candidates (sorted-ish): evaluate with alpha */
    int best=0; int bestlam[4]; int bestal[4];
    int tried=0;
    for(int x=0;x<nc;x++){
        if(cand[x].v>minv+40) continue;
        int mul[4][4];
        memcpy(mul[0],ms[cand[x].m[0]],sizeof(ms[0])); memcpy(mul[1],ms[cand[x].m[1]],sizeof(ms[0]));
        memcpy(mul[2],ms[cand[x].m[2]],sizeof(ms[0])); memcpy(mul[3],ms[cand[x].m[3]],sizeof(ms[0]));
        for(int al0=0;al0<3;al0++)for(int al1=0;al1<3;al1++)for(int al2=0;al2<3;al2++)for(int al3=0;al3<3;al3++){
            int al[4]={al0,al1,al2,al3};
            /* build 27 rows */
            int rr=0;
            for(int tt=0;tt<3;tt++)for(int x0=0;x0<3;x0++)for(int x1=0;x1<3;x1++){
                for(int c=0;c<K;c++){
                    int cls=c/4; int p=c%4;
                    int lam=mul[cls][p], u=al[cls];
                    int b = (tt==0)? (lam+u) : ( (tt==1)? 0 : -lam );
                    int val = (A[cls][0]*x0 + A[cls][1]*x1 + b)%3; if(val<0) val+=3;
                    M[rr][c]=val;
                }
                rr++;
            }
            int sc=scoreM(27);
            tried++;
            if(sc>best){ best=sc; for(int q=0;q<4;q++){bestlam[q]=cand[x].m[q];bestal[q]=al[q];} }
        }
    }
    printf("tried %d, best 27-row score %d\n",tried,best);
    for(int q=0;q<4;q++) printf("class %d: lam multiset idx %d = %d %d %d %d, alpha %d\n",q,bestlam[q],ms[bestlam[q]][0],ms[bestlam[q]][1],ms[bestlam[q]][2],ms[bestlam[q]][3],bestal[q]);

    /* rebuild best and add 4 extra rows greedily */
    {
        int mul[4][4];
        for(int q=0;q<4;q++) memcpy(mul[q],ms[bestlam[q]],sizeof(ms[0]));
        int rr=0;
        for(int tt=0;tt<3;tt++)for(int x0=0;x0<3;x0++)for(int x1=0;x1<3;x1++){
            for(int c=0;c<K;c++){
                int cls=c/4; int p=c%4;
                int lam=mul[cls][p], u=bestal[cls];
                int b = (tt==0)? (lam+u) : ( (tt==1)? 0 : -lam );
                int val=(A[cls][0]*x0+A[cls][1]*x1+b)%3; if(val<0) val+=3;
                M[rr][c]=val;
            }
            rr++;
        }
    }
    /* greedy extras */
    for(int e=0;e<4;e++){
        int nr=27+e;
        int bestrow[K]; int bestgain=-1;
        for(int trial=0;trial<40000;trial++){
            int row[K]; for(int c=0;c<K;c++) row[c]=(int)(xr()%3);
            int gain=0;
            for(int t2=0;t2<NT;t2++){
                int a=tcol[t2][0],b=tcol[t2][1],c2=tcol[t2][2];
                int code=9*row[a]+3*row[b]+row[c2];
                int found=0;
                for(int r2=0;r2<nr;r2++) if(9*M[r2][a]+3*M[r2][b]+M[r2][c2]==code){found=1;break;}
                if(!found) gain++;
            }
            if(gain>bestgain){bestgain=gain;memcpy(bestrow,row,sizeof(row));}
        }
        memcpy(M[nr],bestrow,sizeof(bestrow));
    }
    /* polish extras by single-cell hillclimb */
    int sc=scoreM(R);
    int improved=1;
    while(improved){
        improved=0;
        for(int r=27;r<R;r++)for(int c=0;c<K;c++){
            int old=M[r][c];
            for(int nv=0;nv<3;nv++){
                if(nv==old) continue;
                M[r][c]=nv; int s2=scoreM(R);
                if(s2>sc){sc=s2;improved=1;old=nv;}
                else M[r][c]=old;
            }
        }
    }
    sc=scoreM(R);
    printf("FINAL %d\n",sc);
    FILE*f=fopen("sol_lay.txt","w");
    for(int r=0;r<R;r++){for(int c=0;c<K;c++){fprintf(f,"%d",M[r][c]); if(c<K-1)fprintf(f," ");} fprintf(f,"\n");}
    fclose(f);
    return 0;
}
