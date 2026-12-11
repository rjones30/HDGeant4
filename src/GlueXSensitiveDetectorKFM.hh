//
// GlueXSensitiveDetectorKFM - class header
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026
//
// Sensitive detector for the KLF flux monitor (KFM): the straw tracker
// (gas volumes KGnn, CDC-type response), and the three scintillator
// systems FWC (PZC1, PZF2), FRI (FMYY, FMYS, FRIT, FRIB) and TOF wall
// (FMTF, FMTH, FMTT, FMTB) with FTOF-type response. Readout numbering
// comes from the HDDS identifiers module / layer / row / column / sector.
//
// In the context of the Geant4 event-level multithreading model,
// this class is "thread-local", ie. has thread-local state. Its
// allocator is designed to run within a worker thread context.

#ifndef GlueXSensitiveDetectorKFM_h
#define GlueXSensitiveDetectorKFM_h 1

#include "G4VSensitiveDetector.hh"
#include "G4AutoLock.hh"

#include "GlueXHitKFMstraw.hh"
#include "GlueXHitKFMcounter.hh"
#include "GlueXHitKFMpoint.hh"

class G4Step;
class G4HCofThisEvent;

class GlueXSensitiveDetectorKFM : public G4VSensitiveDetector
{
 public:
   GlueXSensitiveDetectorKFM(const G4String& name);
   GlueXSensitiveDetectorKFM(const GlueXSensitiveDetectorKFM &right);
   GlueXSensitiveDetectorKFM &operator=(const GlueXSensitiveDetectorKFM &right);
   virtual ~GlueXSensitiveDetectorKFM();

   virtual void Initialize(G4HCofThisEvent* hitCollection);
   virtual G4bool ProcessHits(G4Step* step, G4TouchableHistory* ROhist);
   virtual void EndOfEvent(G4HCofThisEvent* hitCollection);

   int GetIdent(std::string div, const G4VTouchable *touch);

   // the scintillator system (1 = FWC, 2 = FRI, 3 = TOF) of a sensitive
   // volume name, 0 for a straw gas volume, -1 if not part of the KFM
   static int GetSystem(const G4String &volname);

 private:
   typedef std::vector<GlueXHitKFMstraw::hitinfo_t> straw_hit_vector_t;

   G4bool ProcessStrawHits(G4Step* step);
   G4bool ProcessCounterHits(G4Step* step, int system);
   void add_hit(GlueXHitKFMcounter *counter, int end, double t,
                double dE, int itrack, int g3type);
   void add_cluster(straw_hit_vector_t &hits,
                    GlueXHitKFMstraw::hitinfo_t &h, int n_p, double t);
   void polint(double *xa, double *ya, int n, double x, double *y, double *dy);

 private:
   GlueXHitsMapKFMstraw* fStrawsMap;
   GlueXHitsMapKFMcounter* fCountersMap;
   GlueXHitsMapKFMpoint* fPointsMap;

   std::map<G4LogicalVolume*, int> fVolumeTable;

   // straw tracker (CDC-type straws, values from the CDC except threshold)
   static const double ELECTRON_CHARGE;
   static double STRAW_TWO_HIT_TIME_RESOL;
   static double STRAW_THRESH_KEV;
   static double STRAW_RADIUS;
   static double STRAW_TIME_WINDOW;
   static double GAS_GAIN;
   static double W_EFF_PER_ION;
   static double N_SECOND_PER_PRIMARY;
   static int STRAW_MAX_HITS;

   const static int CDC_DRIFT_TABLE_LEN = 78;
   static double fDrift_time[CDC_DRIFT_TABLE_LEN];
   static double fDrift_distance[CDC_DRIFT_TABLE_LEN];

   // scintillators (FTOF-type counters, values from the FTOF except
   // threshold and light propagation)
   static double COUNTER_TWO_HIT_TIME_RESOL;
   static double COUNTER_THRESH_MEV;
   static double COUNTER_MAX_TOF;
   static int COUNTER_MAX_HITS;
   static double C_EFFECTIVE;
   static double ATTENUATION_LENGTH_BC408;
   static double ATTENUATION_LENGTH_EJ200;

   static int instanceCount;
   static G4Mutex fMutex;
};

#endif
