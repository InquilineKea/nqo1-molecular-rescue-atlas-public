#include <vector>
#include <cmath>
#include <iostream>
#include <algorithm>
#include <cstdint>
using namespace std;
int main(){
 int nx,ny,nz,na; float o[3]; cin.read((char*)&nx,4);cin.read((char*)&ny,4);cin.read((char*)&nz,4);cin.read((char*)&na,4);cin.read((char*)o,12);
 int n=nx*ny*nz,step[]={ny*nz,nz,1}; vector<float> c(n,8),edge[3]; for(auto &e:edge)e.assign(n,8);
 auto id=[&](int i,int j,int k){return (i*ny+j)*nz+k;};
 for(int l=0;l<na;l++){float p[4];cin.read((char*)p,16);float x=p[0]-o[0],y=p[1]-o[1],z=p[2]-o[2],r=p[3],rad=r+8;
 // Set exact distances within cap (=8 Å). Segment distance to its nearest point is exact.
 int lo[3]={max(0,int(floor(x-rad-1))),max(0,int(floor(y-rad-1))),max(0,int(floor(z-rad-1)))};
 int hi[3]={min(nx-1,int(ceil(x+rad))),min(ny-1,int(ceil(y+rad))),min(nz-1,int(ceil(z+rad)))};
 for(int i=lo[0];i<=hi[0];i++)for(int j=lo[1];j<=hi[1];j++)for(int k=lo[2];k<=hi[2];k++){
 float v[]={x-i,y-j,z-k},sq[3]={v[0]*v[0],v[1]*v[1],v[2]*v[2]};float sum=sq[0]+sq[1]+sq[2];int q=id(i,j,k); if(sum<rad*rad)c[q]=min(c[q],sqrtf(sum)-r);
 for(int a=0;a<3;a++){float t=v[a]-min(1.f,max(0.f,v[a])), ss=max(0.f,sum-sq[a]+t*t);if(ss<rad*rad)edge[a][q]=min(edge[a][q],sqrtf(ss)-r);}
 }}
 cout.write((char*)c.data(),n*4);
 for(auto &e:edge)cout.write((char*)e.data(),n*4);
 for(float probe:{1.4f,2.4f}){
 vector<int32_t> prev(n,-1),queue;queue.reserve(n);
 for(int i=0;i<nx;i++)for(int j=0;j<ny;j++)for(int k=0;k<nz;k++){if(i&&j&&k&&i<nx-1&&j<ny-1&&k<nz-1)continue;int q=id(i,j,k);if(c[q]>=probe){prev[q]=q;queue.push_back(q);}}
 for(size_t h=0;h<queue.size();h++){int q=queue[h],p[3]={q/(ny*nz),q/nz%ny,q%nz},dim[3]={nx,ny,nz};
 for(int a=0;a<3;a++)for(int s:{-1,1}){if(p[a]+s<0||p[a]+s>=dim[a])continue;int r=q+s*step[a];if(prev[r]>=0||c[r]<probe||edge[a][s>0?q:r]<probe)continue;prev[r]=q;queue.push_back(r);}
 }
 cout.write((char*)prev.data(),n*4);
 }
}
