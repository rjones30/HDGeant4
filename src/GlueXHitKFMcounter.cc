//
// GlueXHitKFMcounter - class implementation
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026

#include "GlueXHitKFMcounter.hh"
#include "G4SystemOfUnits.hh"

G4ThreadLocal G4Allocator<GlueXHitKFMcounter>* GlueXHitKFMcounterAllocator = 0;

GlueXHitKFMcounter::GlueXHitKFMcounter(G4int system, G4int layer,
                                       G4int element)
 : G4VHit(),
   system_(system),
   layer_(layer),
   element_(element)
{}

GlueXHitKFMcounter::GlueXHitKFMcounter(const GlueXHitKFMcounter &src)
 : G4VHit()
{
   system_ = src.system_;
   layer_ = src.layer_;
   element_ = src.element_;
   hits = src.hits;
}

int GlueXHitKFMcounter::operator==(const GlueXHitKFMcounter &right) const
{
   if (GetKey() != right.GetKey())
      return 0;
   else if (hits.size() != right.hits.size())
      return 0;

   for (int ih=0; ih < (int)hits.size(); ++ih) {
      if (hits[ih].end_     != right.hits[ih].end_    ||
          hits[ih].dE_GeV   != right.hits[ih].dE_GeV  ||
          hits[ih].t_ns     != right.hits[ih].t_ns    ||
          hits[ih].itrack_  != right.hits[ih].itrack_ ||
          hits[ih].ptype_G3 != right.hits[ih].ptype_G3)
      {
         return 0;
      }
   }
   return 1;
}

GlueXHitKFMcounter &GlueXHitKFMcounter::operator+=(const GlueXHitKFMcounter &right)
{
   if (GetKey() != right.GetKey()) {
      G4cerr << "Error in GlueXHitKFMcounter::operator+=() - "
             << "illegal attempt to merge hits from two different counters!"
             << G4endl;
      return *this;
   }
   std::vector<GlueXHitKFMcounter::hitinfo_t>::iterator hiter = hits.begin();
   std::vector<GlueXHitKFMcounter::hitinfo_t>::const_iterator hitsrc;
   for (hitsrc = right.hits.begin(); hitsrc != right.hits.end(); ++hitsrc) {
      for (; hiter != hits.end(); ++hiter) {
         if (hiter->t_ns > hitsrc->t_ns)
            break;
      }
      hiter = hits.insert(hiter, *hitsrc);
   }
   return *this;
}

void GlueXHitKFMcounter::Draw() const
{
   // not yet implemented
}

void GlueXHitKFMcounter::Print() const
{
   G4cout << "GlueXHitKFMcounter: "
          << "   system = " << system_
          << "   layer = " << layer_
          << "   element = " << element_ << G4endl;
   std::vector<hitinfo_t>::const_iterator hiter;
   for (hiter = hits.begin(); hiter != hits.end(); ++hiter) {
      G4cout << "   end = " << hiter->end_ << G4endl
             << "   dE = " << hiter->dE_GeV << " GeV" << G4endl
             << "   t = " << hiter->t_ns << " ns" << G4endl
             << "   itrack = " << hiter->itrack_ << G4endl
             << "   ptype = " << hiter->ptype_G3 << G4endl
             << G4endl;
   }
}
