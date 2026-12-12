#include "cartan_review.hpp"
Span map_rank(Sector&s,Sector&t,bool stable){
  Span p(stable?t.stable.size():t.nat);
  int j=0;for(auto&w:(stable?s.stable:s.finite))p.push(t.diff(w,stable),j++);
  return p;
}
int main(int argc,char**argv){
  sympl=true;prime=65521;
  Packet packet(argc,argv);
  Sector a({3,3,5,8},0),b({3,3,5,9},0),c({3,3,5,10},0),d({3,3,5,11},0);
  for(auto s:{&a,&b,&c,&d}){s->build();packet.sector(*s);}
  packet.stage("raw_basis_character_and_mixed_Pfaffian");
  auto p=map_rank(a,b,true),q=map_rank(b,c,true);
  assert(p.rank+q.rank==int(b.stable.size()));
  packet.minor("stable8",p);packet.minor("stable9",q);
  Span i(b.stable.size());
  for(int k=0;k<int(a.identity_rows.size());k++){
    Dense v(b.stable.size());
    for(auto [j,z]:a.identity_rows[k])v.add(b.diff(a.stable[j],true),z);
    i.push(v.take(),k);
  }
  packet.minor("restrict8",i);
  auto r=map_rank(a,b,false),s=map_rank(b,c,false);
  assert(r.rank+i.rank==p.rank);
  packet.minor("finite8",r);packet.minor("finite9",s);
  packet.native(a,b);packet.native(b,c);
  packet.stage("stable_and_finite_differentials");
  Diagonal k;k.make(c);packet.diagonal_data(k);
  Span t(d.nat+k.n);
  for(int j=0;j<c.nat;j++){
    Row v=d.diff(c.finite[j]);
    for(auto [h,x]:k.vectors[j])v.push_back({d.nat+h,x});
    t.push(v,j);
  }
  assert(s.rank+t.rank==c.nat);
  packet.minor("joint10",t);
  packet.stage("Cartan_and_Q10_upper_bound");
  int h=b.nat-s.rank-r.rank;
  Span dual(b.nat);
  for(int j:r.witness)assert(dual.push(b.diff(a.finite[j]),j)>=0);
  for(int j:s.witness)assert(dual.push({{j,1}},a.nat+j)>=0);
  auto complement=dual.free_cols();
  assert(int(complement.size())==h);
  for(int j:complement)assert(dual.push({{j,1}},a.nat+j)>=0);
  packet.indices("cycles",complement);packet.minor("detector9",dual);
  packet.stage("Cramer_cycles_and_detectors");
  vector<Row> cols;
  audit::check_lift(k);
  for(int j:r.witness)cols.push_back(audit::boundary(b,a.finite[j],false));
  assert(audit::sparse_det(cols,r.lead,b.nat)==r.det);
  for(int j:s.witness)cols.push_back({{j,1}});
  for(int j:complement)cols.push_back({{j,1}});
  assert(audit::sparse_det(cols,dual.lead,b.nat)==dual.det);
  cols.clear();
  for(int j:s.witness)cols.push_back(audit::boundary(c,b.finite[j],false));
  assert(audit::sparse_det(cols,s.lead,c.nat)==s.det);
  packet.stage("independent_dihedral_split_and_transposed_minors");
  // Scalar requirements below are postconditions only.
  assert(h==1&&r.rank==1607&&s.rank==1081);
  packet.finish(r.rank,s.rank,h,0,"\"stable_cohomology\":0, \"stable_specialization_image\":0, \"joint_next_rank\":"+to_string(t.rank));
}
