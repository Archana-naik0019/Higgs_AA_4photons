import numpy as np
import awkward as ak
import uproot
import hist
import matplotlib.pyplot as plt
from coffea.nanoevents import NanoEventsFactory, NanoAODSchema
from coffea import processor
from coffea.analysis_tools import PackedSelection
import vector
vector.register_awkward()

class HtoaaAnalysis(processor.ProcessorABC):
    def __init__(self, output_file):
        self.output_file = output_file
        
        self.h_gen_n_after = hist.Hist.new.Reg(10, 0, 10, name="n").Int64()
        self.h_reco_n_after = hist.Hist.new.Reg(10, 0, 10, name="n").Int64()
        
        self.h_gen_pt1 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_gen_pt2 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_gen_pt3 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_gen_pt4 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()

        self.h_reco_pt1 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_reco_pt2 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_reco_pt3 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()
        self.h_reco_pt4 = hist.Hist.new.Reg(200, 0, 200, name="pt").Double()

        #pass
        
    @property
    def accumulator(self):
        return self
    
    def process(self, events):
        
        genparts = events.GenPart
        
        is_photon = (abs(genparts.pdgId) == 22) & (genparts.status == 1)

        mother_idx = genparts.genPartIdxMother
        valid_mother = mother_idx >= 0

        mother_pdgid = ak.where(
            valid_mother,genparts.pdgId[mother_idx],-999)

        photon_from_A = (
            is_photon & valid_mother & (abs(mother_pdgid) == 35))
        
        
        photon_pt  = genparts.pt[photon_from_A]
        photon_eta = genparts.eta[photon_from_A]
        photon_phi = genparts.phi[photon_from_A]
        
        n_photons = ak.num(photon_pt, axis=1)
        
        my_events = (n_photons == 4) # these are the events that go in my denominator
        Events_of_interest = ak.sum(my_events)
        
        photon_pt  = photon_pt[my_events]
        photon_eta = photon_eta[my_events]
        photon_phi = photon_phi[my_events]
        
        #Now I do everything within the domain of "my_events"
        
        #defining the eta-mask
        abs_eta = np.abs(photon_eta)
        mask_eta = abs_eta < 2.5
        mask_gap = (abs_eta < 1.4442) | (abs_eta > 1.566)
        eta_selection = mask_eta & mask_gap
        
        photon_pt  = photon_pt[eta_selection]
        photon_eta = photon_eta[eta_selection]
        photon_phi = photon_phi[eta_selection]
        
        #sorting in descending pt order
        idx = ak.argsort(photon_pt, axis=1, ascending=False)
        photon_pt  = photon_pt[idx]
        photon_eta = photon_eta[idx]
        photon_phi = photon_phi[idx]
        
        #padding
        photon_pt  = ak.pad_none(photon_pt, 4)
        photon_eta = ak.pad_none(photon_eta, 4)
        photon_phi = ak.pad_none(photon_phi, 4)
        
        gen_pt4 = photon_pt  #to fill hists
        self.h_gen_pt1.fill(pt=ak.drop_none(gen_pt4[:,0]))
        self.h_gen_pt2.fill(pt=ak.drop_none(gen_pt4[:,1]))
        self.h_gen_pt3.fill(pt=ak.drop_none(gen_pt4[:,2]))
        self.h_gen_pt4.fill(pt=ak.drop_none(gen_pt4[:,3]))

        print("\n gen-photons before pt cuts")
        for i in range(min(10, len(photon_pt))):
            print(f"Event {i}: {ak.to_list(photon_pt[i])}")
        print("======================================\n")
        
        #Diphoton trigger to filter events
        trigger_pass = (
            ak.fill_none(photon_pt[:,0] > 30, False)
            &
            ak.fill_none(photon_pt[:,1] > 18, False))
        
        surviving_photons = photon_pt[trigger_pass] # photons from events surviving diphoton trigger
        
        pass_photons = surviving_photons > 15        
        
        #rank = ak.local_index(photon_pt)
        #threshold = ak.where(rank == 0, 30, ak.where(rank == 1, 18, 15))        
        #pass_photons = photon_pt > threshold
        
        print("\n gen-photons after pt cuts")
        pass_photons = ak.fill_none(pass_photons, False)
        selected_gen_pt = surviving_photons[pass_photons]
        for i in range(min(10, len(selected_gen_pt))):
            print(f"Event {i}: {ak.to_list(selected_gen_pt[i])}")
        print("=====================================\n")
        
        n_photons_after_pt = ak.sum(pass_photons, axis=1)
        self.h_gen_n_after.fill(n=n_photons_after_pt)
        
        n2 = ak.sum(n_photons_after_pt == 2)
        n3 = ak.sum(n_photons_after_pt == 3)
        n4 = ak.sum(n_photons_after_pt == 4)

        total_events = len(events)
        
        print("Event summary")
        print("====================================")

        print(f"Total events in the file : {total_events}")
        print(f"Total events of interest : {Events_of_interest}")
        print(f"Events with 2 photons : {n2}")
        print(f"Events with 3 photons : {n3}")
        print(f"Events with 4 photons : {n4}")

        print("====================================\n")
        
        #reco level studies
        reco_photons = events.Photon[my_events] # considering only the "my_events"
        
        reco_pt  = reco_photons.pt
        reco_eta = reco_photons.eta
        reco_phi = reco_photons.phi
        
        abs_eta = np.abs(reco_eta)
        mask_eta = abs_eta < 2.5
        mask_gap = (abs_eta < 1.4442) | (abs_eta > 1.566)
               
        mask_mva = reco_photons.mvaID_WP90 #mvaID cut
        
        mask_eta_only = mask_eta & mask_gap
        
        reco_pt  = reco_pt[mask_eta_only]
        reco_eta = reco_eta[mask_eta_only]
        reco_phi = reco_phi[mask_eta_only]
        
        idx = ak.argsort(reco_pt, axis=1, ascending=False) # sorting in descending pt

        reco_pt  = reco_pt[idx]
        reco_eta = reco_eta[idx]
        reco_phi = reco_phi[idx]
        
        #padding
        reco_pt  = ak.pad_none(reco_pt, 4)
        reco_eta = ak.pad_none(reco_eta, 4)
        reco_phi = ak.pad_none(reco_phi, 4)
        
        reco_pt4 = reco_pt # to fill hists
        self.h_reco_pt1.fill(pt=ak.drop_none(reco_pt[:,0]))
        self.h_reco_pt2.fill(pt=ak.drop_none(reco_pt[:,1]))
        self.h_reco_pt3.fill(pt=ak.drop_none(reco_pt[:,2]))
        self.h_reco_pt4.fill(pt=ak.drop_none(reco_pt[:,3]))

        
        mask_quality = mask_mva[mask_eta_only]
        #mask_quality = mask_eta & mask_gap & mask_mva
        
        reco_pt  = reco_pt[mask_quality]
        reco_eta = reco_eta[mask_quality]
        reco_phi = reco_phi[mask_quality]
        
        
        
        print("\n reco-photons before pt cuts")
        for i in range(min(10, len(reco_pt))):
            print(f"Event {i}: {ak.to_list(reco_pt[i])}")
        print("=======================================\n")
        
        
        #Diphoton trigger to filter events
        reco_pt_pad = ak.pad_none(reco_pt, 2)

        lead    = ak.fill_none(reco_pt_pad[:,0], 0)
        sublead = ak.fill_none(reco_pt_pad[:,1], 0)
        trigger_pass_reco = (lead > 30) & (sublead > 18)
        
        surviving_reco_photons = reco_pt[trigger_pass_reco] # photons from events surviving diphoton trigger
        
        pass_reco_photons = surviving_reco_photons > 15
        
        #rank = ak.local_index(reco_pt)        
        #threshold = ak.where(rank == 0, 30, ak.where(rank == 1, 18, 15))        
        #pass_reco_photons = reco_pt > threshold
        
        print("\n reco-photons after pt cuts")
        pass_reco_photons = ak.fill_none(pass_reco_photons, False)
        selected_reco_pt = surviving_reco_photons[pass_reco_photons]
        for i in range(min(10, len(selected_reco_pt))):
            print(f"Event {i}: {ak.to_list(selected_reco_pt[i])}")
        print("======================================\n")

        
        n_reco_pass = ak.sum(pass_reco_photons, axis=1)
        self.h_reco_n_after.fill(n=n_reco_pass)

        r2 = ak.sum(n_reco_pass == 2)
        r3 = ak.sum(n_reco_pass == 3)
        r4 = ak.sum(n_reco_pass == 4)

        print("Event summary (reco photons)")
        print("====================================")

        print(f"Total events in the file : {total_events}")
        print(f"Total events of interest : {Events_of_interest}")
        print(f"Events with 2 reco photons : {r2}")
        print(f"Events with 3 reco photons : {r3}")
        print(f"Events with 4 reco photons : {r4}")

        print("====================================\n")
             
               
        return {}


    def postprocess(self, accumulator):
        
        with uproot.recreate(self.output_file) as f:
            f["gen_nphotons_after"] = self.h_gen_n_after.to_numpy()
            f["reco_nphotons_after"] = self.h_reco_n_after.to_numpy()
            
            f["gen_pt1"] = self.h_gen_pt1.to_numpy()
            f["gen_pt2"] = self.h_gen_pt2.to_numpy()
            f["gen_pt3"] = self.h_gen_pt3.to_numpy()
            f["gen_pt4"] = self.h_gen_pt4.to_numpy()
            
            f["reco_pt1"] = self.h_reco_pt1.to_numpy()
            f["reco_pt2"] = self.h_reco_pt2.to_numpy()
            f["reco_pt3"] = self.h_reco_pt3.to_numpy()
            f["reco_pt4"] = self.h_reco_pt4.to_numpy()

        return accumulator

def main(input_file, output_file):  
    
    events = NanoEventsFactory.from_root(
        f"{input_file}:Events",
        schemaclass=NanoAODSchema
    ).events()

    processor_instance = HtoaaAnalysis(output_file)
    processor_instance.process(events)
    processor_instance.postprocess(None)


if __name__ == "__main__":
    
    input_file = [
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A15_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A20_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A25_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A30_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A35_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A40_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A45_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A50_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A55_merged.root",
        "/eos/user/a/arnaik/Higgs_MS/Signal_MC_PostEESamples/A60_merged.root",
    ]
    
    for f in input_file:
        out = f.split("/")[-1].replace(".root", "_out.root")
        
        print(f"Processing: {f}")
        print(f"Output: {out}")
        
        main(f, out)



        
        
        
        
        
        
        
        
        
        
        