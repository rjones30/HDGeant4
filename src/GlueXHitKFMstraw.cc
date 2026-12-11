//
// GlueXHitKFMstraw - class implementation
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026

#include "GlueXHitKFMstraw.hh"
#include "G4SystemOfUnits.hh"

G4ThreadLocal G4Allocator<GlueXHitKFMstraw>* GlueXHitKFMstrawAllocator = 0;

GlueXHitKFMstraw::GlueXHitKFMstraw(G4int module, G4int layer,
                                   G4int straw, G4int piece)
 : G4VHit(),
   module_(module),
   layer_(layer),
   straw_(straw),
   piece_(piece)
{}

GlueXHitKFMstraw::GlueXHitKFMstraw(const GlueXHitKFMstraw &src)
 : G4VHit()
{
   module_ = src.module_;
   layer_ = src.layer_;
   straw_ = src.straw_;
   piece_ = src.piece_;
   hits = src.hits;
}

int GlueXHitKFMstraw::operator==(const GlueXHitKFMstraw &right) const
{
   if (GetKey() != right.GetKey())
      return 0;
   else if (hits.size() != right.hits.size())
      return 0;

   for (int ih=0; ih < (int)hits.size(); ++ih) {
      if (hits[ih].track_   != right.hits[ih].track_  ||
          hits[ih].q_fC     != right.hits[ih].q_fC    ||
          hits[ih].t_ns     != right.hits[ih].t_ns    ||
          hits[ih].d_cm     != right.hits[ih].d_cm    ||
          hits[ih].itrack_  != right.hits[ih].itrack_ ||
          hits[ih].t0_ns    != right.hits[ih].t0_ns   ||
          hits[ih].t1_ns    != right.hits[ih].t1_ns   ||
          hits[ih].x0_g     != right.hits[ih].x0_g    ||
          hits[ih].x1_g     != right.hits[ih].x1_g    ||
          hits[ih].ptype_G3 != right.hits[ih].ptype_G3)
      {
         return 0;
      }
   }
   return 1;
}

GlueXHitKFMstraw &GlueXHitKFMstraw::operator+=(const GlueXHitKFMstraw &right)
{
   if (GetKey() != right.GetKey()) {
      G4cerr << "Error in GlueXHitKFMstraw::operator+=() - "
             << "illegal attempt to merge hits from two different straws!"
             << G4endl;
      return *this;
   }
   std::vector<GlueXHitKFMstraw::hitinfo_t>::iterator hiter = hits.begin();
   std::vector<GlueXHitKFMstraw::hitinfo_t>::const_iterator hitsrc;
   for (hitsrc = right.hits.begin(); hitsrc != right.hits.end(); ++hitsrc) {
      for (; hiter != hits.end(); ++hiter) {
         if (hiter->t_ns > hitsrc->t_ns)
            break;
      }
      hiter = hits.insert(hiter, *hitsrc);
   }
   return *this;
}

void GlueXHitKFMstraw::Draw() const
{
   // not yet implemented
}

void GlueXHitKFMstraw::Print() const
{
   G4cout << "GlueXHitKFMstraw: "
          << "   module = " << module_
          << "   layer = " << layer_
          << "   straw = " << straw_
          << "   piece = " << piece_ << G4endl;
   std::vector<hitinfo_t>::const_iterator hiter;
   for (hiter = hits.begin(); hiter != hits.end(); ++hiter) {
      G4cout << "   q = " << hiter->q_fC << " fC" << G4endl
             << "   t = " << hiter->t_ns << " ns" << G4endl
             << "   d = " << hiter->d_cm << " cm" << G4endl
             << "   track = " << hiter->track_ << G4endl
             << "   itrack = " << hiter->itrack_ << G4endl
             << "   ptype = " << hiter->ptype_G3 << G4endl
             << "   t0 = " << hiter->t0_ns << " ns" << G4endl
             << "   t1 = " << hiter->t1_ns << " ns" << G4endl
             << "   x0 = (" << hiter->x0_g[0]/cm << ","
                            << hiter->x0_g[1]/cm << ","
                            << hiter->x0_g[2]/cm << ")cm"
                            << " in global coordinates" << G4endl
             << "   x1 = (" << hiter->x1_g[0]/cm << ","
                            << hiter->x1_g[1]/cm << ","
                            << hiter->x1_g[2]/cm << ")cm"
                            << " in global coordinates" << G4endl
             << G4endl;
   }
}
