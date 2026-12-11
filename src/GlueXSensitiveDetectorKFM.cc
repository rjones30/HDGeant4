//
// GlueXSensitiveDetectorKFM - class implementation
//
// author: richard.t.jones at uconn.edu
// version: december 10, 2026
//
// KLF flux monitor (KFM) hits, written into the hddm_s klongFluxMonitor
// element. Straws follow GlueXSensitiveDetectorCDC (drift time from the
// CDC drift table without magnetic field: the KFM straw at 0.90 of the
// CDC voltage has the CDC field profile out to its wall at r 0.3885 cm;
// gas gain and ionization as in the CDC; two-hit resolution, hit limit
// and time window from CDC/cdc_parms). The scintillators follow
// GlueXSensitiveDetectorFTOF (two-hit resolution and hit limit from
// TOF/tof_parms), with light propagation to each PMT: effective speed
// c/1.58, attenuation length 210 cm (BC408: FWC, FRI) or 400 cm (EJ-200:
// TOF bars), from S. Fegan. The simulation thresholds are a tiny 0.001
// keV, so that essentially every deposit is kept; realistic thresholds
// are applied in mcsmear.

#include "GlueXSensitiveDetectorKFM.hh"
#include "GlueXDetectorConstruction.hh"
#include "GlueXPrimaryGeneratorAction.hh"
#include "GlueXUserEventInformation.hh"
#include "GlueXUserTrackInformation.hh"
#include "HddmOutput.hh"

#include <CLHEP/Random/RandPoisson.h>
#include <Randomize.hh>

#include "G4VPhysicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4EventManager.hh"
#include "G4HCofThisEvent.hh"
#include "G4Step.hh"
#include "G4SDManager.hh"
#include "G4VSolid.hh"
#include "G4ios.hh"

#include <JANA/JApplication.h>
#include <JANA/Calibrations/JCalibrationManager.h>

#include <stdlib.h>

static const double fC = 1e-15 * coulomb;
const double GlueXSensitiveDetectorKFM::ELECTRON_CHARGE = 1.6022e-4*fC;

// Straws: defaults, overwritten from ccdb CDC/cdc_parms where noted
double GlueXSensitiveDetectorKFM::STRAW_TWO_HIT_TIME_RESOL = 25*ns; // ccdb
int GlueXSensitiveDetectorKFM::STRAW_MAX_HITS = 1000;               // ccdb
double GlueXSensitiveDetectorKFM::STRAW_TIME_WINDOW = 1312*ns;      // ccdb
double GlueXSensitiveDetectorKFM::STRAW_THRESH_KEV = 0.001;
double GlueXSensitiveDetectorKFM::STRAW_RADIUS = 0.3885*cm;
double GlueXSensitiveDetectorKFM::GAS_GAIN = 1e5;
double GlueXSensitiveDetectorKFM::N_SECOND_PER_PRIMARY = 1.94;
double GlueXSensitiveDetectorKFM::W_EFF_PER_ION = 29.5*eV;
double GlueXSensitiveDetectorKFM::fDrift_time[CDC_DRIFT_TABLE_LEN];
double GlueXSensitiveDetectorKFM::fDrift_distance[CDC_DRIFT_TABLE_LEN];

// Scintillators: defaults, overwritten from ccdb TOF/tof_parms where noted
double GlueXSensitiveDetectorKFM::COUNTER_TWO_HIT_TIME_RESOL = 25*ns; // ccdb
int GlueXSensitiveDetectorKFM::COUNTER_MAX_HITS = 25;                 // ccdb
double GlueXSensitiveDetectorKFM::COUNTER_MAX_TOF = 1000*ns;          // as FTOF
double GlueXSensitiveDetectorKFM::COUNTER_THRESH_MEV = 1e-6;
double GlueXSensitiveDetectorKFM::C_EFFECTIVE = (29.9792458/1.58)*cm/ns;
double GlueXSensitiveDetectorKFM::ATTENUATION_LENGTH_BC408 = 210.*cm;
double GlueXSensitiveDetectorKFM::ATTENUATION_LENGTH_EJ200 = 400.*cm;

// FWC flat-layer wedge (PZF2): distance of its outer straight edge from
// the beam axis, measured along the wedge centre line = local x axis
static const double FWC_FLAT_OUTER_APOTHEM = 37.3103*cm;

int GlueXSensitiveDetectorKFM::instanceCount = 0;
G4Mutex GlueXSensitiveDetectorKFM::fMutex = G4MUTEX_INITIALIZER;

GlueXSensitiveDetectorKFM::GlueXSensitiveDetectorKFM(const G4String& name)
 : G4VSensitiveDetector(name),
   fStrawsMap(0), fCountersMap(0), fPointsMap(0)
{
   collectionName.insert("KFMStrawHitsCollection");
   collectionName.insert("KFMCounterHitsCollection");
   collectionName.insert("KFMPointsCollection");

   // The rest of this only needs to happen once, the first time an object
   // of this type is instantiated for this configuration of geometry and
   // fields. If the geometry or fields change in such a way as to modify
   // the drift-time properties of hits in the KFM, you must delete all old
   // objects of this class and create new ones.

   G4AutoLock barrier(&fMutex);
   if (instanceCount++ == 0) {
      int runno = HddmOutput::getRunNo();
      extern JApplication *japp;
      if (japp == 0) {
         G4cerr << "Error in GlueXSensitiveDetector constructor - "
                << "jana global DApplication object not set, "
                << "cannot continue." << G4endl;
         exit(-1);
      }
      JCalibration *jcalib = japp->GetService<JCalibrationManager>()->GetJCalibration(runno);
      std::map<string, float> cdc_parms;
      jcalib->Get("CDC/cdc_parms", cdc_parms);
      STRAW_TWO_HIT_TIME_RESOL = cdc_parms.at("CDC_TWO_HIT_RESOL")*ns;
      STRAW_MAX_HITS = cdc_parms.at("CDC_MAX_HITS");
      STRAW_TIME_WINDOW = cdc_parms.at("CDC_TIME_WINDOW")*ns;

      // the KFM is far outside the solenoid field
      int nvalues = CDC_DRIFT_TABLE_LEN;
      std::vector< std::map<std::string, float> > values;
      jcalib->Get("CDC/cdc_drift_table::NoBField", values);
      for (int k=0; k < nvalues; ++k) {
         fDrift_distance[k] = 0.01 * k; // 100 micron increments;
         fDrift_time[k] = values[k]["t"] * 1000; // from us to ns
      }

      std::map<string, float> tof_parms;
      jcalib->Get("TOF/tof_parms", tof_parms);
      COUNTER_TWO_HIT_TIME_RESOL = tof_parms.at("TOF_TWO_HIT_RESOL")*ns;
      COUNTER_MAX_HITS = tof_parms.at("TOF_MAX_PAD_HITS");

      G4cout << "KFM: straw parameters from ccdb CDC, scintillator "
             << "parameters from ccdb TOF (two-hit resolution "
             << STRAW_TWO_HIT_TIME_RESOL/ns << " / "
             << COUNTER_TWO_HIT_TIME_RESOL/ns << " ns)" << G4endl;
   }
}

GlueXSensitiveDetectorKFM::GlueXSensitiveDetectorKFM(
                     const GlueXSensitiveDetectorKFM &src)
 : G4VSensitiveDetector(src),
   fStrawsMap(src.fStrawsMap), fCountersMap(src.fCountersMap),
   fPointsMap(src.fPointsMap)
{
   G4AutoLock barrier(&fMutex);
   ++instanceCount;
}

GlueXSensitiveDetectorKFM &GlueXSensitiveDetectorKFM::operator=(const
                                         GlueXSensitiveDetectorKFM &src)
{
   G4AutoLock barrier(&fMutex);
   *(G4VSensitiveDetector*)this = src;
   fStrawsMap = src.fStrawsMap;
   fCountersMap = src.fCountersMap;
   fPointsMap = src.fPointsMap;
   return *this;
}

GlueXSensitiveDetectorKFM::~GlueXSensitiveDetectorKFM()
{
   G4AutoLock barrier(&fMutex);
   --instanceCount;
}

int GlueXSensitiveDetectorKFM::GetSystem(const G4String &volname)
{
   if (volname.size() == 4 && volname.substr(0,2) == "KG")
      return 0;
   else if (volname == "PZC1" || volname == "PZF2")
      return 1;
   else if (volname == "FMYY" || volname == "FMYS" ||
            volname == "FRIT" || volname == "FRIB")
      return 2;
   else if (volname == "FMTF" || volname == "FMTH" ||
            volname == "FMTT" || volname == "FMTB")
      return 3;
   return -1;
}

void GlueXSensitiveDetectorKFM::Initialize(G4HCofThisEvent* hce)
{
   fStrawsMap = new
               GlueXHitsMapKFMstraw(SensitiveDetectorName, collectionName[0]);
   fCountersMap = new
               GlueXHitsMapKFMcounter(SensitiveDetectorName, collectionName[1]);
   fPointsMap = new
               GlueXHitsMapKFMpoint(SensitiveDetectorName, collectionName[2]);
   G4SDManager *sdm = G4SDManager::GetSDMpointer();
   hce->AddHitsCollection(sdm->GetCollectionID(collectionName[0]), fStrawsMap);
   hce->AddHitsCollection(sdm->GetCollectionID(collectionName[1]), fCountersMap);
   hce->AddHitsCollection(sdm->GetCollectionID(collectionName[2]), fPointsMap);
}

G4bool GlueXSensitiveDetectorKFM::ProcessHits(G4Step* step,
                                              G4TouchableHistory* /* ROhist */)
{
   if (step->GetTotalEnergyDeposit() == 0)
      return false;
   const G4VTouchable* touch = step->GetPreStepPoint()->GetTouchable();
   int system = GetSystem(touch->GetVolume()->GetLogicalVolume()->GetName());
   if (system == 0)
      return ProcessStrawHits(step);
   else if (system > 0)
      return ProcessCounterHits(step, system);
   return false;
}

G4bool GlueXSensitiveDetectorKFM::ProcessStrawHits(G4Step* step)
{
   double dEsum = step->GetTotalEnergyDeposit();
   const G4ThreeVector &pin = step->GetPreStepPoint()->GetMomentum();
   const G4ThreeVector &xin = step->GetPreStepPoint()->GetPosition();
   const G4ThreeVector &xout = step->GetPostStepPoint()->GetPosition();
   double tin = step->GetPreStepPoint()->GetGlobalTime();
   double tout = step->GetPostStepPoint()->GetGlobalTime();
   G4ThreeVector x = (xin + xout) / 2;
   G4ThreeVector dx = xout - xin;
   double t = (tin + tout) / 2;

   // straw (gas) local frame: wire along the z axis
   const G4VTouchable* touch = step->GetPreStepPoint()->GetTouchable();
   const G4AffineTransform &local_from_global = touch->GetHistory()
                                                     ->GetTopTransform();
   G4ThreeVector xinlocal = local_from_global.TransformPoint(xin);
   G4ThreeVector xoutlocal = local_from_global.TransformPoint(xout);

   // For particles that range out inside the active volume, the
   // "out" time may sometimes be set to something enormously high.
   // This screws up the hit. Check for this case here by looking
   // at tout and making sure it is less than 1 second. If it's
   // not, then just use tin for "t".

   if (tout > 1.0*s)
      t = tin;

   double drin = xinlocal.perp();
   double drout = xoutlocal.perp();

   // Find x2local = the point of closest approach to the wire
   G4ThreeVector dxlocal = xoutlocal - xinlocal;
   double alpha = -(xinlocal[0] * dxlocal[0] +
                    xinlocal[1] * dxlocal[1]) / (dxlocal.perp2() + 1e-30);
   G4ThreeVector xpoca = xinlocal + alpha * dxlocal;
   double alpha01 = (alpha < 0)? 0 : (alpha > 1)? 1 : alpha;
   G4ThreeVector x2local = xinlocal + alpha01 * dxlocal;

   // Tracks that pass through the wire volume: as in the CDC, a segment
   // starting within 50 microns of the wire is the exit from the wire
   // and is ignored; a segment entering near the straw wall and ending
   // at the wire is counted twice (both halves of the crossing).

   if (drin < 0.0050*cm) {
      return false;
   }
   if (drin > (STRAW_RADIUS - 0.0200*cm) && drout < 0.0050*cm) {
      x = xout;
      t = tout;
      dx *= 2;
      dEsum *= 2;
   }

   double dradius = xpoca.perp();
   double dr = dx.mag();
   double dEdx = (dr > 1e-3*cm)? dEsum/dr : 0;

   int module = GetIdent("module", touch);
   int layer = GetIdent("layer", touch);
   int straw = GetIdent("row", touch);
   int piece = GetIdent("column", touch);
   if (module < 1 || layer < 1 || straw < 1 || piece < 0) {
      G4cerr << "GlueXSensitiveDetectorKFM::ProcessHits error - "
             << "hdds geometry for the KFM straws is missing the "
             << "module / layer / row / column identifiers, "
             << "cannot continue!" << G4endl;
      exit(1);
   }

   // Post the hit to the points list in the
   // order of appearance in the event simulation.

   G4Track *track = step->GetTrack();
   G4int trackID = track->GetTrackID();
   GlueXUserTrackInformation *trackinfo = (GlueXUserTrackInformation*)
                                           track->GetUserInformation();
   G4int itrack = trackinfo->GetGlueXTrackID();
   int pdgtype = track->GetDynamicParticle()->GetPDGcode();
   int g3type = GlueXPrimaryGeneratorAction::ConvertPdgToGeant3(pdgtype);
   if (trackinfo->GetGlueXHistory() == 0) {
      G4int key = fPointsMap->entries();
      GlueXHitKFMpoint* lastPoint = (*fPointsMap)[key - 1];
      // No more than one truth point per straw layer
      if (lastPoint == 0 || lastPoint->track_ != trackID ||
          lastPoint->system_ != 0 || lastPoint->module_ != module ||
          lastPoint->layer_ != layer)
      {
         GlueXHitKFMpoint newPoint;
         newPoint.system_ = 0;
         newPoint.module_ = module;
         newPoint.layer_ = layer;
         newPoint.E_GeV = step->GetPreStepPoint()->GetTotalEnergy()/GeV;
         newPoint.dEdx_GeV_cm = dEdx/(GeV/cm);
         newPoint.dradius_cm = dradius/cm;
         newPoint.ptype_G3 = g3type;
         newPoint.track_ = trackID;
         newPoint.trackID_ = itrack;
         newPoint.primary_ = (track->GetParentID() == 0);
         newPoint.t_ns = t/ns;
         newPoint.x_cm = x[0]/cm;
         newPoint.y_cm = x[1]/cm;
         newPoint.z_cm = x[2]/cm;
         newPoint.px_GeV = pin[0]/GeV;
         newPoint.py_GeV = pin[1]/GeV;
         newPoint.pz_GeV = pin[2]/GeV;
         fPointsMap->add(key, newPoint);
      }
   }

   // Post the hit to the straw hits map, ordered by straw index

   if (dEsum > 0) {
      int key = GlueXHitKFMstraw::GetKey(module, layer, straw, piece);
      GlueXHitKFMstraw *strawhit = (*fStrawsMap)[key];
      if (strawhit == 0) {
         GlueXHitKFMstraw newstraw(module, layer, straw, piece);
         fStrawsMap->add(key, newstraw);
         strawhit = (*fStrawsMap)[key];
      }

      // Add the hit to the hits vector, maintaining track time ordering,
      // re-ordering according to hit times will take place and end of event.

      int merge_hit = 0;
      straw_hit_vector_t::iterator hiter;
      for (hiter = strawhit->hits.begin(); hiter != strawhit->hits.end(); ++hiter) {
         if (itrack == hiter->itrack_ && fabs(tin - hiter->t1_ns*ns) < 0.01) {
            merge_hit = 1;
            break;
         }
         else if (hiter->t0_ns*ns > tin) {
            break;
         }
      }
      if (merge_hit) {
         double d_cm = x2local.perp()/cm;
         if (d_cm < hiter->d_cm)
            hiter->d_cm = d_cm;
         hiter->q_fC += dEsum;
         hiter->t1_ns = tout/ns;
         hiter->x1_g = xout;
      }
      else {       // create new hit
         hiter = strawhit->hits.insert(hiter, GlueXHitKFMstraw::hitinfo_t());
         hiter->track_ = trackID;
         hiter->q_fC = dEsum;
         hiter->d_cm = x2local.perp()/cm;
         hiter->itrack_ = itrack;
         hiter->ptype_G3 = g3type;
         hiter->t0_ns = tin/ns;
         hiter->t1_ns = tout/ns;
         hiter->x0_g = xin;
         hiter->x1_g = xout;
      }
   }
   return true;
}

G4bool GlueXSensitiveDetectorKFM::ProcessCounterHits(G4Step* step, int system)
{
   double dEsum = step->GetTotalEnergyDeposit();
   const G4ThreeVector &pin = step->GetPreStepPoint()->GetMomentum();
   const G4ThreeVector &xin = step->GetPreStepPoint()->GetPosition();
   const G4ThreeVector &xout = step->GetPostStepPoint()->GetPosition();
   double Ein = step->GetPreStepPoint()->GetTotalEnergy();
   double tin = step->GetPreStepPoint()->GetGlobalTime();
   double tout = step->GetPostStepPoint()->GetGlobalTime();
   G4ThreeVector x = (xin + xout) / 2;
   double t = (tin + tout) / 2;

   const G4VTouchable* touch = step->GetPreStepPoint()->GetTouchable();
   const G4AffineTransform &local_from_global = touch->GetHistory()
                                                     ->GetTopTransform();
   G4ThreeVector xlocal = local_from_global.TransformPoint(x);

   // For particles that range out inside the active volume, the
   // "out" time may sometimes be set to something enormously high.
   // This screws up the hit. Check for this case here by looking
   // at tout and making sure it is less than 1 second. If it's
   // not, then just use tin for "t".

   if (tout > 1.0*s)
      t = tin;

   // Identify the counter and the light paths to its PMTs:
   // dist[end] < 0 means no PMT at that end

   G4LogicalVolume *lvol = touch->GetVolume()->GetLogicalVolume();
   G4String volname = lvol->GetName();
   G4ThreeVector pmin, pmax;   // bounding box of the counter, local frame
   lvol->GetSolid()->BoundingLimits(pmin, pmax);
   int layer = 1;
   int element = -1;
   double dist[2] = {-1, -1};
   double atten = ATTENUATION_LENGTH_BC408;
   if (system == 1) {
      layer = GetIdent("layer", touch);
      element = GetIdent("sector", touch);
      if (volname == "PZC1") {
         // conical-layer plate: local z runs from the inner (narrow)
         // end to the outer (wide) end where the PMT sits
         dist[0] = pmax[2] - xlocal[2];
      }
      else {
         // flat-layer wedge: centred on the local x axis
         dist[0] = FWC_FLAT_OUTER_APOTHEM - xlocal[0];
      }
   }
   else {
      // strips and bars run along their local y axis
      double hy = pmax[1];
      element = GetIdent("row", touch);
      int column = GetIdent("column", touch);
      if (system == 2) {
         layer = GetIdent("layer", touch);
      }
      else {
         atten = ATTENUATION_LENGTH_EJ200;
      }
      if (column != 2)
         dist[0] = hy - xlocal[1];
      if (column != 1)
         dist[1] = hy + xlocal[1];
   }
   if (layer < 1 || element < 1) {
      G4cerr << "GlueXSensitiveDetectorKFM::ProcessHits error - "
             << "hdds geometry for the KFM counter " << volname
             << " is missing its readout identifiers, "
             << "cannot continue!" << G4endl;
      exit(1);
   }

   G4Track *track = step->GetTrack();
   G4int trackID = track->GetTrackID();
   int pdgtype = track->GetDynamicParticle()->GetPDGcode();
   int g3type = GlueXPrimaryGeneratorAction::ConvertPdgToGeant3(pdgtype);
   GlueXUserTrackInformation *trackinfo = (GlueXUserTrackInformation*)
                                          track->GetUserInformation();
   int itrack = trackinfo->GetGlueXTrackID();
   if (trackinfo->GetGlueXHistory() == 0) {
      G4int key = fPointsMap->entries();
      GlueXHitKFMpoint* lastPoint = (*fPointsMap)[key - 1];
      // No more than one truth point per track and counter layer
      if (lastPoint == 0 || lastPoint->track_ != trackID ||
          lastPoint->system_ != system || lastPoint->layer_ != layer)
      {
         GlueXHitKFMpoint newPoint;
         newPoint.system_ = system;
         newPoint.module_ = 0;
         newPoint.layer_ = layer;
         newPoint.E_GeV = Ein/GeV;
         newPoint.dEdx_GeV_cm = 0;
         newPoint.dradius_cm = 0;
         newPoint.ptype_G3 = g3type;
         newPoint.track_ = trackID;
         newPoint.trackID_ = itrack;
         newPoint.primary_ = (track->GetParentID() == 0);
         newPoint.t_ns = t/ns;
         newPoint.x_cm = x[0]/cm;
         newPoint.y_cm = x[1]/cm;
         newPoint.z_cm = x[2]/cm;
         newPoint.px_GeV = pin[0]/GeV;
         newPoint.py_GeV = pin[1]/GeV;
         newPoint.pz_GeV = pin[2]/GeV;
         fPointsMap->add(key, newPoint);
      }
   }

   // Post the hit to the hits map, ordered by system, layer, element

   if (dEsum > 0) {
      int key = GlueXHitKFMcounter::GetKey(system, layer, element);
      GlueXHitKFMcounter *counter = (*fCountersMap)[key];
      if (counter == 0) {
         GlueXHitKFMcounter newcounter(system, layer, element);
         fCountersMap->add(key, newcounter);
         counter = (*fCountersMap)[key];
      }
      for (int end=0; end < 2; ++end) {
         if (dist[end] < 0)
            continue;
         double tend = t + dist[end] / C_EFFECTIVE;
         double dEend = dEsum * exp(-dist[end] / atten);
         if (dEend > 0 && tend < COUNTER_MAX_TOF)
            add_hit(counter, end, tend, dEend, itrack, g3type);
      }
   }
   return true;
}

void GlueXSensitiveDetectorKFM::add_hit(GlueXHitKFMcounter *counter,
                                        int end, double t, double dE,
                                        int itrack, int g3type)
{
   // Add the hit to the hits vector of this counter, maintaining time
   // ordering; as in the FTOF, a hit within the two-hit resolution of
   // an earlier one on the same PMT is merged into it, keeping the
   // earlier time (and the identity of the earlier particle).

   std::vector<GlueXHitKFMcounter::hitinfo_t>::iterator hiter;
   for (hiter = counter->hits.begin(); hiter != counter->hits.end(); ++hiter) {
      if (hiter->end_ == end &&
          fabs(hiter->t_ns*ns - t) < COUNTER_TWO_HIT_TIME_RESOL)
      {
         hiter->dE_GeV += dE/GeV;
         if (hiter->t_ns*ns > t) {
            hiter->t_ns = t/ns;
            hiter->itrack_ = itrack;
            hiter->ptype_G3 = g3type;
         }
         return;
      }
   }
   for (hiter = counter->hits.begin(); hiter != counter->hits.end(); ++hiter) {
      if (hiter->t_ns*ns > t)
         break;
   }
   hiter = counter->hits.insert(hiter, GlueXHitKFMcounter::hitinfo_t());
   hiter->end_ = end;
   hiter->t_ns = t/ns;
   hiter->dE_GeV = dE/GeV;
   hiter->itrack_ = itrack;
   hiter->ptype_G3 = g3type;
}

void GlueXSensitiveDetectorKFM::EndOfEvent(G4HCofThisEvent*)
{
   std::map<int, GlueXHitKFMstraw*> *straws = fStrawsMap->GetMap();
   std::map<int, GlueXHitKFMcounter*> *counters = fCountersMap->GetMap();
   std::map<int, GlueXHitKFMpoint*> *points = fPointsMap->GetMap();
   if (straws->size() == 0 && counters->size() == 0 && points->size() == 0)
      return;
   std::map<int, GlueXHitKFMstraw*>::iterator siter;
   std::map<int, GlueXHitKFMcounter*>::iterator citer;
   std::map<int, GlueXHitKFMpoint*>::iterator piter;

   if (verboseLevel > 1) {
      G4cout << G4endl
             << "--------> Hits Collection: in this event there are "
             << straws->size() << " straws with hits in the KFM: "
             << G4endl;
      for (siter = straws->begin(); siter != straws->end(); ++siter)
         siter->second->Print();

      G4cout << G4endl
             << "--------> Hits Collection: in this event there are "
             << counters->size() << " counters with hits in the KFM: "
             << G4endl;
      for (citer = counters->begin(); citer != counters->end(); ++citer)
         citer->second->Print();

      G4cout << G4endl
             << "--------> Hits Collection: in this event there are "
             << points->size() << " truth points in the KFM: "
             << G4endl;
      for (piter = points->begin(); piter != points->end(); ++piter)
         piter->second->Print();
   }

   // pack hits into ouptut hddm record

   G4EventManager* mgr = G4EventManager::GetEventManager();
   G4VUserEventInformation* info = mgr->GetUserInformation();
   hddm_s::HDDM *record = ((GlueXUserEventInformation*)info)->getOutputRecord();
   if (record == 0) {
      G4cerr << "GlueXSensitiveDetectorKFM::EndOfEvent error - "
             << "hits seen but no output hddm record to save them into, "
             << "cannot continue!" << G4endl;
      exit(1);
   }

   if (record->getPhysicsEvents().size() == 0)
      record->addPhysicsEvents();
   if (record->getHitViews().size() == 0)
      record->getPhysicsEvent().addHitViews();
   hddm_s::HitView &hitview = record->getPhysicsEvent().getHitView();
   if (hitview.getKlongFluxMonitors().size() == 0)
      hitview.addKlongFluxMonitors();
   hddm_s::KlongFluxMonitor &kfm = hitview.getKlongFluxMonitor();

   // Collect and output the kfmStrawTruthHits, as in the CDC

   for (siter = straws->begin(); siter != straws->end(); ++siter) {

      // Merge multiple segments from a single track into one, and
      // apply the drift time algorithm to get a single hit time for each.

      straw_hit_vector_t &splits = siter->second->hits;
      straw_hit_vector_t hits;
      while (splits.size() > 0) {
         for (unsigned int ih=1; ih < splits.size(); ++ih) {
            if (fabs(splits[ih].t0_ns - splits[0].t1_ns) < 0.5*ns) {
               splits[0].t1_ns = splits[ih].t1_ns;
               splits[0].q_fC += splits[ih].q_fC;
               if (splits[ih].d_cm < splits[0].d_cm)
                  splits[0].d_cm = splits[ih].d_cm;
               splits[0].x1_g = splits[ih].x1_g;
               splits.erase(splits.begin() + ih);
               --ih;
            }
         }
         if (splits[0].q_fC/keV > STRAW_THRESH_KEV) {

            // Simulate number of primary ion pairs.
            // The total number of ion pairs depends on the energy deposition
            // and the effective average energy to produce a pair.

            double t = (splits[0].t0_ns + splits[0].t1_ns)*ns / 2;
            double n_p_mean = (splits[0].q_fC / W_EFF_PER_ION) /
                              (1 + N_SECOND_PER_PRIMARY);
            int n_p = CLHEP::RandPoisson::shoot(n_p_mean);
            add_cluster(hits, splits[0], n_p, t);
         }
         splits.erase(splits.begin());
      }

      // New reduced hit list is ordered by hit time

      straw_hit_vector_t::iterator hiter;
      for (hiter = hits.begin(); hiter != hits.end(); ++hiter) {
         int merge_hits = 0;
         straw_hit_vector_t::iterator iter;
         for (iter = splits.begin(); iter != splits.end(); ++iter) {
            if (fabs(hiter->t_ns - iter->t_ns) < STRAW_TWO_HIT_TIME_RESOL) {
               merge_hits = 1;
               break;
            }
            else if (hiter->t_ns < iter->t_ns) {
               break;
            }
         }
         if (merge_hits) {
            if (hiter->t_ns < iter->t_ns) {
               double q_fC = iter->q_fC;
               *iter = *hiter;
               iter->q_fC += q_fC;
            }
            else {
               iter->q_fC += hiter->q_fC;
            }
         }
         else {
            splits.insert(iter, *hiter);
         }
      }
      hits.swap(splits);   // write the merged, time-ordered list

      if (hits.size() > 0) {
         hddm_s::KfmStrawList straw = kfm.addKfmStraws(1);
         straw(0).setModule(siter->second->module_);
         straw(0).setLayer(siter->second->layer_);
         straw(0).setStraw(siter->second->straw_);
         straw(0).setPiece(siter->second->piece_);
         int hitscount = hits.size();
         if (hitscount > STRAW_MAX_HITS) {
            hitscount = STRAW_MAX_HITS;
            G4cerr << "GlueXSensitiveDetectorKFM::EndOfEvent warning: "
                   << "straw hit count " << hitscount
                   << " overflows MAX_HITS=" << STRAW_MAX_HITS
                   << ", " << hits.size() - hitscount << " hits discarded."
                   << G4endl;
         }
         for (int ih=0; ih < hitscount; ++ih) {
            hddm_s::KfmStrawTruthHitList thit = straw(0).addKfmStrawTruthHits(1);
            thit(0).setQ(hits[ih].q_fC);
            thit(0).setT(hits[ih].t_ns);
            thit(0).setD(hits[ih].d_cm);
            thit(0).setItrack(hits[ih].itrack_);
            thit(0).setPtype(hits[ih].ptype_G3);
         }
      }
   }

   // Collect and output the scintillator truth hits, as in the FTOF

   for (citer = counters->begin(); citer != counters->end(); ++citer) {
      std::vector<GlueXHitKFMcounter::hitinfo_t> &hits = citer->second->hits;
      // apply a pulse height threshold cut
      for (unsigned int ih=0; ih < hits.size(); ++ih) {
         if (hits[ih].dE_GeV*1e3 <= COUNTER_THRESH_MEV) {
            hits.erase(hits.begin() + ih);
            --ih;
         }
      }
      if (hits.size() == 0)
         continue;
      int system = citer->second->system_;
      int maxhits = (system == 1)? COUNTER_MAX_HITS : 2 * COUNTER_MAX_HITS;
      int hitscount = hits.size();
      if (hitscount > maxhits) {
         G4cerr << "GlueXSensitiveDetectorKFM::EndOfEvent warning: "
                << "max counter hit count " << maxhits
                << " exceeded, " << hitscount - maxhits
                << " hits discarded." << G4endl;
         hitscount = maxhits;
      }
      if (system == 1) {
         hddm_s::KfmFwcCounterList counter = kfm.addKfmFwcCounters(1);
         counter(0).setLayer(citer->second->layer_);
         counter(0).setWedge(citer->second->element_);
         for (int ih=0; ih < hitscount; ++ih) {
            hddm_s::KfmFwcTruthHitList thit = counter(0).addKfmFwcTruthHits(1);
            thit(0).setDE(hits[ih].dE_GeV);
            thit(0).setT(hits[ih].t_ns);
            thit(0).setItrack(hits[ih].itrack_);
            thit(0).setPtype(hits[ih].ptype_G3);
         }
      }
      else if (system == 2) {
         hddm_s::KfmFriCounterList counter = kfm.addKfmFriCounters(1);
         counter(0).setLayer(citer->second->layer_);
         counter(0).setStrip(citer->second->element_);
         for (int ih=0; ih < hitscount; ++ih) {
            hddm_s::KfmFriTruthHitList thit = counter(0).addKfmFriTruthHits(1);
            thit(0).setEnd(hits[ih].end_);
            thit(0).setDE(hits[ih].dE_GeV);
            thit(0).setT(hits[ih].t_ns);
            thit(0).setItrack(hits[ih].itrack_);
            thit(0).setPtype(hits[ih].ptype_G3);
         }
      }
      else {
         hddm_s::KfmTofCounterList counter = kfm.addKfmTofCounters(1);
         counter(0).setBar(citer->second->element_);
         for (int ih=0; ih < hitscount; ++ih) {
            hddm_s::KfmTofTruthHitList thit = counter(0).addKfmTofTruthHits(1);
            thit(0).setEnd(hits[ih].end_);
            thit(0).setDE(hits[ih].dE_GeV);
            thit(0).setT(hits[ih].t_ns);
            thit(0).setItrack(hits[ih].itrack_);
            thit(0).setPtype(hits[ih].ptype_G3);
         }
      }
   }

   // Collect and output the truth points

   GlueXUserEventInformation* eventinfo = (GlueXUserEventInformation*)info;
   for (piter = points->begin(); piter != points->end(); ++piter) {
      GlueXHitKFMpoint *pt = piter->second;
      int itrack = pt->track_;
      const GlueXUserEventInformation::parent_history_t *parent_history;
      if (pt->system_ == 0) {
         hddm_s::KfmStrawTruthPointList point = kfm.addKfmStrawTruthPoints(1);
         point(0).setModule(pt->module_);
         point(0).setLayer(pt->layer_);
         point(0).setDEdx(pt->dEdx_GeV_cm);
         point(0).setDradius(pt->dradius_cm);
         point(0).setPrimary(pt->primary_);
         point(0).setPtype(pt->ptype_G3);
         point(0).setPx(pt->px_GeV);
         point(0).setPy(pt->py_GeV);
         point(0).setPz(pt->pz_GeV);
         point(0).setX(pt->x_cm);
         point(0).setY(pt->y_cm);
         point(0).setZ(pt->z_cm);
         point(0).setT(pt->t_ns);
         point(0).setTrack(pt->track_);
         hddm_s::TrackIDList tid = point(0).addTrackIDs();
         tid(0).setItrack(pt->trackID_);
         while ((parent_history = eventinfo->GetParentHistory(itrack))) {
            hddm_s::TrackOriginList origin = point(0).addTrackOrigins(1);
            origin(0).setItrack(parent_history->parent_id);
            origin(0).setPtype(parent_history->g3type);
            origin(0).setX(parent_history->x0[0]/cm);
            origin(0).setY(parent_history->x0[1]/cm);
            origin(0).setZ(parent_history->x0[2]/cm);
            origin(0).setT(parent_history->t0/ns);
            itrack = parent_history->parent_id;
         }
      }
      else {
         hddm_s::KfmScintTruthPointList point = kfm.addKfmScintTruthPoints(1);
         point(0).setSystem(pt->system_);
         point(0).setLayer(pt->layer_);
         point(0).setE(pt->E_GeV);
         point(0).setPrimary(pt->primary_);
         point(0).setPtype(pt->ptype_G3);
         point(0).setPx(pt->px_GeV);
         point(0).setPy(pt->py_GeV);
         point(0).setPz(pt->pz_GeV);
         point(0).setX(pt->x_cm);
         point(0).setY(pt->y_cm);
         point(0).setZ(pt->z_cm);
         point(0).setT(pt->t_ns);
         point(0).setTrack(pt->track_);
         hddm_s::TrackIDList tid = point(0).addTrackIDs();
         tid(0).setItrack(pt->trackID_);
         while ((parent_history = eventinfo->GetParentHistory(itrack))) {
            hddm_s::TrackOriginList origin = point(0).addTrackOrigins(1);
            origin(0).setItrack(parent_history->parent_id);
            origin(0).setPtype(parent_history->g3type);
            origin(0).setX(parent_history->x0[0]/cm);
            origin(0).setY(parent_history->x0[1]/cm);
            origin(0).setZ(parent_history->x0[2]/cm);
            origin(0).setT(parent_history->t0/ns);
            itrack = parent_history->parent_id;
         }
      }
   }
}

void GlueXSensitiveDetectorKFM::add_cluster(straw_hit_vector_t &hits,
                                            GlueXHitKFMstraw::hitinfo_t &hit,
                                            int n_p, double t)
{
   // As GlueXSensitiveDetectorCDC::add_cluster without magnetic field
   // and without the driftclusters option.

   double dradius_cm = hit.d_cm;
   double my_t_ns;
   double my_t_err;
   int i = (int)(dradius_cm * 100);
   if (i >= CDC_DRIFT_TABLE_LEN - 3) {
      // Do a crude linear extrapolation
      my_t_ns = fDrift_time[CDC_DRIFT_TABLE_LEN - 3] +
                (dradius_cm - fDrift_distance[CDC_DRIFT_TABLE_LEN - 3]) *
                (fDrift_time[CDC_DRIFT_TABLE_LEN - 1] -
                 fDrift_time[CDC_DRIFT_TABLE_LEN - 3]) / 0.02;
   }
   else {
      int index = (i < 1)? 0 : i - 1;

      // Interpolate over the drift table to find
      // an approximation for the drift time
      polint(&fDrift_distance[index],
             &fDrift_time[index], 4, dradius_cm, &my_t_ns, &my_t_err);
   }
   double tdrift_ns = my_t_ns;

   // Prevent unphysical times (drift electrons arriving
   // at wire before particle passes the doca to the wire)
   double v_max = 0.08; // guess for now based on Garfield, near wire
   double tmin_ns = dradius_cm / v_max;
   if (tdrift_ns < tmin_ns) {
      tdrift_ns = tmin_ns;
   }
   double total_time = t + tdrift_ns*ns;

   // Skip cluster if the time would go beyond readout window
   if (total_time > STRAW_TIME_WINDOW) {
      hit.q_fC = 0;
      hit.t_ns = 0;
      return;
   }

   // Total number of ion pairs.  On average for each primary ion
   // pair produced there are n_s secondary ion pairs produced.  The
   // probability distribution is a compound poisson distribution
   // that requires generating two Poisson variables.
   double n_s_mean = n_p * N_SECOND_PER_PRIMARY;
   int n_s = CLHEP::RandPoisson::shoot(n_s_mean);
   int n_t = n_s + n_p;
   hit.q_fC = n_t * GAS_GAIN * ELECTRON_CHARGE/fC;
   hit.t_ns = total_time/ns;
   hits.push_back(hit);
}

void GlueXSensitiveDetectorKFM::polint(double *xa, double *ya, int n,
                                       double x, double *y, double *dy)
{
   // Copy of GlueXSensitiveDetectorCDC::polint, from the "polint"
   // routine of Press, William H., Brian P. Flannery, Saul A. Teukolsky
   // and William T. Vetterling, 1986, "Numerical Recipes: The Art of
   // Scientific Computing" (Fortran), Cambrigde University Press,
   // pp. 80-82.

   double c[8];
   double d[8];
   if (n > 8) {
      *y = 0.0;
      *dy = 1.e9;
      return;
   }
   int ins = 0;
   double dif = fabs(x-xa[0]);
   for (int i = 0; i < n; ++i) {
      double dift = fabs(x-xa[i]);
      if (dift < dif) {
         ins = i;
         dif = dift;
      }
      c[i] = ya[i];
      d[i] = ya[i];
   }
   *y = ya[ins];
   ins = ins-1;
   for (int im = 0; im < n-1; ++im) {
      for (int i = 0; i < n-im-1; ++i) {
         double ho = xa[i]-x;
         double hp = xa[i+im+1]-x;
         double w = c[i+1]-d[i];
         double den = ho-hp;
         if (den == 0) {
            fprintf(stderr, "polint error: den = 0\n" );
            fprintf(stderr, "polint error: setting y = 0 and dy = 1e9\n" );
            *y = 0.0;
            *dy = 1.e9;
            return;
         }
         den = w/den;
         d[i] = hp*den;
         c[i] = ho*den;
      }
      if (2*(ins+1) < n-im-1) {
         *dy = c[ins+1];
      }
      else {
         *dy = d[ins];
         ins = ins-1;
      }
      *y = (*y)+(*dy);
   }
}

int GlueXSensitiveDetectorKFM::GetIdent(std::string div,
                                        const G4VTouchable *touch)
{
   const HddsG4Builder* bldr = GlueXDetectorConstruction::GetBuilder();
   std::map<std::string, std::vector<int> >::const_iterator iter;
   std::map<std::string, std::vector<int> > *identifiers;
   int max_depth = touch->GetHistoryDepth();
   for (int depth = 0; depth < max_depth; ++depth) {
      G4VPhysicalVolume *pvol = touch->GetVolume(depth);
      G4LogicalVolume *lvol = pvol->GetLogicalVolume();
      int volId = fVolumeTable[lvol];
      if (volId == 0) {
         volId = bldr->getVolumeId(lvol);
         fVolumeTable[lvol] = volId;
      }
      identifiers = &Refsys::fIdentifierTable[volId];
      if ((iter = identifiers->find(div)) != identifiers->end()) {
         int copyNum = touch->GetCopyNumber(depth);
         copyNum += (dynamic_cast<G4PVPlacement*>(pvol))? -1 : 0;
         return iter->second[copyNum];
      }
   }
   return -1;
}
