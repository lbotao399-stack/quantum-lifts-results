#include "frame.hpp"
#include "proper.hpp"
#include "cartan_review.hpp"

void write_frames(Packet&packet,Frames&f,Sector&s){
  packet.sector(s);
  packet.log<<"evaluations "<<f.checked<<"\n";
  for(auto&[_,b]:f.blocks)for(auto&r:b.samples){
    packet.log<<"sample "<<encode(r.content)<<" "<<r.seed<<" "<<b.stable[r.lead]<<"\n";
  }
}
void independent(const Sector&a,const Sector&b,Frames&f,const Diagonal&d,const vector<Poly>&products,const Echelon&table){
  audit::check_lift(d);
  for(auto&p:products)audit::check_singlet(p);
  int n=table.piv.size();
  vector<vector<int>> m(n,vector<int>(n));
  for(int j=0;j<n;j++){
    int tag=table.witness[j];
    vector<int> values;
    if(tag<0){
      values.resize(b.nat+d.n);
      for(auto [k,x]:d.vectors.at(a.nat-1-tag))values[b.nat+k]=x;
    }else{
      auto w=a.finite.at(tag);
      auto alt=audit::boundary(b,w,true);
      values=f.image(b,alt);
      values.resize(b.nat+d.n);
      for(auto [k,x]:audit::literal(w,d))values[b.nat+k]=x;
    }
    for(int k=0;k<n;k++)m[k][j]=red(values[table.piv[k]]);
  }
  assert(audit::transpose_det(m)==table.det);
}

int main(int argc,char**argv){
  prime=251;sympl=false;
  Packet packet(argc,argv);
  Factors z;z.make(packet.log);
  auto products=cartan::singlets();int pr=products.size();
  for(auto&p:products){
    packet.log<<"product "<<p.size();
    for(auto [w,v]:p)packet.log<<" "<<w<<" "<<v;
    packet.log<<'\n';
  }
  packet.stage("all_factor_channels_and_integral_Cartan_products");
  unique_ptr<Sector> prev;
  int rank[10]{},dim[10]{},joint=0;
  for(int i=5;i<=9;i++){
    auto cur=make_unique<Sector>(Charge{4,4,3,i},-1);
    Frames f;f.make(*cur);write_frames(packet,f,*cur);
    dim[i]=cur->nat;
    packet.stage("finite_frame_"+to_string(i));
    if(prev){
      auto&s=*prev;
      packet.native(s,*cur);
      Diagonal d{};
      if(i==8){d.make(s,products);packet.diagonal_data(d);}
      Echelon table(cur->nat+d.n);
      if(i==8){
        for(int j=0;j<pr;j++){
          vector<int>v(cur->nat+d.n);
          for(auto [k,x]:d.vectors.at(s.nat+j))v[cur->nat+k]=x;
          assert(table.insert(v,-1-j));
        }
      }
      vector<int> rows,columns,cycle,components;
      for(int j=0;j<s.nat;j++){
        auto v=f.image(*cur,cur->diff(s.finite[j],true));
        if(i==8){
          v.resize(cur->nat+d.n);
          for(auto [k,x]:d.vectors[j])v[cur->nat+k]=x;
        }
        if(table.insert(v,j)){
          int h=table.piv.back();
          if(h<cur->nat){rows.push_back(h);columns.push_back(j);}
          else cycle.push_back(j);
        }
      }
      packet.minor("joint"+to_string(i-1),table.piv,table.witness,table.det);
      rank[i-1]=rows.size();
      if(i==8){
        for(int j:table.piv)if(j>=cur->nat)components.push_back(j-cur->nat);
        packet.indices("D_rows",rows);packet.indices("D_columns",columns);
        packet.indices("cycles",cycle);packet.indices("detector_components",components);
        joint=table.piv.size();
      }
      packet.stage("differential_"+to_string(i-1));
      if(i==8){
        independent(s,*cur,f,d,products,table);
        packet.stage("independent_split_diagonal_and_transposed_minor");
      }
    }
    prev=move(cur);
  }
  assert(rank[5]+rank[6]==dim[6]&&rank[7]+rank[8]==dim[8]);
  const int h=dim[7]-rank[6]-rank[7];
  assert(joint==dim[7]-rank[6]);
  // Scalar requirements below are postconditions only.
  assert(rank[6]==825&&rank[7]==1037&&h==34&&pr==33&&h-pr==1);
  packet.finish(rank[6],rank[7],h,pr,"\"joint_rank\":"+to_string(joint)+", \"parity_assignments\":"+to_string(z.raw)+", \"nonempty_chain_pairs\":"+to_string(z.retained)+", \"productive_channels\":"+to_string(z.live));
}
