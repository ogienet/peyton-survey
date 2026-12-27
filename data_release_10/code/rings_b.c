// smooth model of a galaxy: rings of light whose brightness may change around the ring (terms m=0,1,2,3,4), fitted robustly
#include <math.h>
#include <string.h>
#include <stdlib.h>
#define NN 19
#define RSYM 12.5
static const float ND[NN]={0,.8,1.7,2.6,3.5,4.5,5.7,7.1,9,12,16,21,27,34,42,52,63,75,90};
#define MA 9
// angular terms: 0:1  1,2: m=1  3,4: m=2  5,6: m=3  7,8: m=4 ; which nodes have them
static int has(int k,int a){ if(a==0) return 1; if(k==0) return 0; if(a<=2) return k<=11; if(a<=4) return 1; if(a<=6) return k<=8; return k>=2&&k<=14; }
int iso(const float*im,const unsigned char*bad,int n,double x0,double y0,double q,double pa,double nz,double sysf,float*mod,unsigned char*msk,int nit,double clip){
  int id[NN][MA],np=0; for(int k=0;k<NN;k++)for(int a=0;a<MA;a++) id[k][a]=has(k,a)?np++:-1;
  int N=n*n; float*re=malloc(N*4),*W=malloc(N*4*MA); int*kk=malloc(N*4); float*fr=malloc(N*4); double c=cos(pa),s=sin(pa);
  for(int y=0;y<n;y++)for(int x=0;x<n;x++){ int i=y*n+x; double u=(x-x0)*c+(y-y0)*s,v=-(x-x0)*s+(y-y0)*c; double U=u*sqrt(q),Vv=v/sqrt(q); double r=sqrt(U*U+Vv*Vv); re[i]=r; int k=0; while(k<NN-2&&r>=ND[k+1])k++; kk[i]=k; fr[i]=r>=ND[NN-1]?1.f:(float)((r-ND[k])/(ND[k+1]-ND[k])); double t=atan2(Vv,U); float*w=W+i*MA; w[0]=1; w[1]=cos(t);w[2]=sin(t);w[3]=cos(2*t);w[4]=sin(2*t);w[5]=cos(3*t);w[6]=sin(3*t);w[7]=cos(4*t);w[8]=sin(4*t); }
  double*A=malloc(np*np*8),*b=malloc(np*8),*x=calloc(np,8); memset(msk,0,N); float*wt=malloc(N*4); for(int i=0;i<N;i++) wt[i]=1.f; float*tmp=malloc(N*4); float*dev=malloc(N*4);
  // first weights: rough light profile (mean light in rings)
  { double su[64]={0},cn[64]={0}; for(int i=0;i<N;i++) if(!bad[i]){ int k=re[i]; if(k<64){su[k]+=im[i];cn[k]++;} } for(int i=0;i<N;i++){ int k=re[i]; if(k>63)k=63; double m=cn[k]>0?su[k]/cn[k]:0; if(m<0)m=0; wt[i]=1/(nz*nz+.0225*m*m); } }
  static const double SY[8]={.15,.10,.06,.035,.02,.012,.012,.012},CL[8]={6,4.5,3.6,3.,2.7,2.6,2.6,2.6};
  for(int it=0;it<nit;it++){
    memset(A,0,np*np*8); memset(b,0,np*8);
    for(int i=0;i<N;i++){ if(bad[i]||msk[i]||re[i]>74) continue; int k=kk[i]; float f=fr[i]; int ix[2*MA]; float va[2*MA]; int m=0; for(int j=0;j<2;j++){ float h=j?f:1-f; if(h<=0) continue; for(int a=0;a<MA;a++) if(id[k+j][a]>=0){ ix[m]=id[k+j][a]; va[m++]=h*W[i*MA+a]; } } float w=wt[i]; for(int p=0;p<m;p++){ double wp=w*va[p]; b[ix[p]]+=wp*im[i]; for(int r=0;r<m;r++) if(ix[r]<=ix[p]) A[ix[p]*np+ix[r]]+=wp*va[r]; } }
    for(int k=0;k<NN;k++)for(int a=0;a<MA;a++) if(id[k][a]>=0){ int p=id[k][a]; double t=A[p*np+p]; A[p*np+p]=t*(1+(a?.02:1e-6))+1e-9+(a>4?.03*t:0); if(t<=0) A[p*np+p]=1; }
    // Cholesky
    int okc=1; for(int i=0;i<np&&okc;i++)for(int j=0;j<=i;j++){ double t=A[i*np+j]; for(int k=0;k<j;k++) t-=A[i*np+k]*A[j*np+k]; if(i==j){ if(t<=0){okc=0;break;} A[i*np+i]=sqrt(t);} else A[i*np+j]=t/A[j*np+j]; }
    if(!okc){ free(re);free(W);free(kk);free(fr);free(A);free(b);free(x);free(wt);free(tmp);free(dev); return 1; }
    for(int i=0;i<np;i++){ double t=b[i]; for(int k=0;k<i;k++) t-=A[i*np+k]*x[k]; x[i]=t/A[i*np+i]; } for(int i=np-1;i>=0;i--){ double t=x[i]; for(int k=i+1;k<np;k++) t-=A[k*np+i]*x[k]; x[i]=t/A[i*np+i]; }
    for(int i=0;i<N;i++){ int k=kk[i]; double t=0; for(int j=0;j<2;j++){ float h=j?fr[i]:1-fr[i]; for(int a=0;a<MA;a++) if(id[k+j][a]>=0) t+=h*W[i*MA+a]*x[id[k+j][a]]; } mod[i]=t; }
    if(it==nit-1) break;
    double sy=SY[it<7?it+1:7],cl=CL[it<8?it:7]; if(sy<sysf) sy=sysf;
    for(int i=0;i<N;i++){ double sg=sqrt(nz*nz+sy*sy*mod[i]*mod[i]); wt[i]=1/(sg*sg); tmp[i]=bad[i]?0:(im[i]-mod[i])/sg; }
    // mask what sticks out (3x3 mean, so that whole arcs go), but never more than 45 of 100 pixels of one ring
    for(int i=0;i<N;i++) dev[i]=0; for(int y=1;y<n-1;y++)for(int xx=1;xx<n-1;xx++){ int i=y*n+xx; double t=0; for(int a=-1;a<2;a++)for(int d=-1;d<2;d++) t+=tmp[i+a*n+d]; dev[i]=t/3.; }
    double cr[NN]; for(int k=0;k<NN;k++){ cr[k]=cl; for(int u=0;u<12;u++){ int c0=0,c1=0; for(int i=0;i<N;i++) if(kk[i]==k&&!bad[i]){ c0++; if(dev[i]>cr[k]) c1++; } if(c1<=.45*c0) break; cr[k]*=1.5; } }
    memset(msk,0,N); for(int y=1;y<n-1;y++)for(int xx=1;xx<n-1;xx++){ int i=y*n+xx; if(re[i]<4.5) continue; int hit=dev[i]>cr[kk[i]]||dev[i]<-8; if(hit&&re[i]<RSYM&&dev[i]>0){ /* near the center a real arc sticks out on one side only; the galaxy's own shape does so on both */ int ox=(int)lround(2*x0-xx),oy=(int)lround(2*y0-y); if(ox>0&&oy>0&&ox<n-1&&oy<n-1&&dev[i]-dev[oy*n+ox]<.75*cr[kk[i]]) hit=0; } if(hit) for(int a=-1;a<2;a++)for(int d=-1;d<2;d++) msk[i+a*n+d]=1; }
  }
  free(re);free(W);free(kk);free(fr);free(A);free(b);free(x);free(wt);free(tmp);free(dev); return 0; }
