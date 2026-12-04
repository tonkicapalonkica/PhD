from opentrons import protocol_api #for the protocol to know all the commands etc.
import json #to import custom labware for the simulation. JSON is a format for storing and transporting data. json module in Python 
#is used to work with JSON (JavaScript Object Notation) data - allows to parse JSON strings and convert them into Python objects, and vice versa

#metadata
metadata = {
    "apiLevel": "2.16", #version of the API which is the code for the OT2 (can be found on the OT website)
    "protocol Name": "55 AG two single surfactants + 1 dye/drug on two plates, 400 microL, filter deep well plate into deep receiver plate, Greiner tips",
    "description": "solubilisation power of two single surfactants for one dye/drug with triplicates on two filter deep well plates (0.5 mL; "
    "one plate per surfactant triplicate) into Axygen deep well plate (1.1 mL), final volume 400 microL (initial volume in wells 2/6/10E, "
    "3/7/11A-C, 3/7/11F, 4/8/12B 440 microL for serial dilution into wells 4/8/12A,C-F; initial volume in wells 2/6/10G 484 microL for serial "
    "dilution into wells 4/8/12B) with Greiner 300 microL pipette tips",
    "author": "Antonia"
} #viticaste zagrade don't have to be in a separate row, they can go straight after the text, but it is more clear if in a new row

#protocol run function - the whole def is the protocol
def run(protocol: protocol_api.ProtocolContext): #this row always has to be exactly like this, no changes!
    
    #1. Load labware - This includes any tips, plates, tubes, etc.

    #Pipette tips
    #P300
    #For simulation - #for Greiner custom tips, this is only needed for simulation, does not exist in reality, and only for Greiner tips
    #tiprack_path = r"C:/Users/anton/Desktop/PhD/TonTon/labware/greinerbioonesapphire_96_tiprack_300ul.json" 
    #P300tips1 = protocol.load_labware_from_definition(json.load(open(tiprack_path)), 11) #there is a way to define and import objects: name (P300tips) and then the rest
    #P300tips2 = protocol.load_labware_from_definition(json.load(open(tiprack_path)), 6)

    #For OT2
    P300tips1 = protocol.load_labware("greinerbioonesapphire_96_tiprack_300ul", 11) #"xyz" is name of the file, number is deck slot
    P300tips2 = protocol.load_labware("greinerbioonesapphire_96_tiprack_300ul", 6)
    P300tips3 = protocol.load_labware("greinerbioonesapphire_96_tiprack_300ul", 3)

    #P20
    #same for simulation and for OT2 because it is a standard OT2 labware which exists in the library
    P20tips = protocol.load_labware("opentrons_96_tiprack_20ul", 7) #the number tells it the position on the deck

    #Stocks and labware
    reservoir = protocol.load_labware("usascientific_12_reservoir_22ml", 5) #you cannot tell it what liquid is where, just where to go (A1 etc, but we do this later)
    
    #filter plates with receiver plates do not exist in OT library so we have to add them, and make different code for simulation and OT2, like with Greiner tips
    
    #for simulation
    #filterplatepath = r"C:/Users/anton/Desktop/PhD/TonTon/labware/milliporemultiscreensolvinert0.5mlfilterplates0.45hydrophilicptfewith1.1mlaxygendeepwellplatereceiver_96_wellplate_500ul.json"
    #fplate1 = protocol.load_labware_from_definition(json.load(open(filterplatepath)), 8) #fplate = filter plate with receiver plate
    #fplate2 = protocol.load_labware_from_definition(json.load(open(filterplatepath)), 9)  

    #for OT2
    fplate1 = protocol.load_labware("milliporemultiscreensolvinert0.5mlfilterplates0.45hydrophilicptfewith1.1mlaxygendeepwellplatereceiver_96_wellplate_500ul", 8)
    fplate2 = protocol.load_labware("milliporemultiscreensolvinert0.5mlfilterplates0.45hydrophilicptfewith1.1mlaxygendeepwellplatereceiver_96_wellplate_500ul", 9)
    
    #2. load Pipettes (OT calles them instrument)
    P300single = protocol.load_instrument("p300_single_gen2", "right", tip_racks=[P300tips1, P300tips2, P300tips3])
    P20single = protocol.load_instrument("p20_single_gen2", "left", tip_racks=[P20tips])

    #set blow out flow rate
    flowrate_blowout = 12 #it is not possible to set the flow rate for each step individually, just globally for each pipette. This is unnecessarily slow for water, but needed for surfactants.
    P300single.flow_rate.blow_out = flowrate_blowout
    P20single.flow_rate.blow_out = flowrate_blowout

    #P20single.set_flow_rate(aspirate=2, dispense=1.2) #function can be called at any time to set the dispense and aspirate flow rates for the pipette, in ul/s. The dispense speed also controls the speed of blow_out.?
    #P300single.set_flow_rate(aspirate=20, dispense=12) #ChatGPT says default is 92.86 uL/s for aspirate and 92.86 uL/s for dispense, OT2 website says 46.43 uL/s for both. Judging by the information of actual dispensing/aspirating speeds given by the OT2 app, ChatGPT is correct.

    #3. Steps for experiments:
    #3.a surfactants

    #transfer 400 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1A of first plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A1"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate1["A1"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A1"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate1["A1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A1"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate1["B1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["B1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C1"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D1"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D1"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1E of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate1["E1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate1["F1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 1 stock 1 (A1 of reservoir) into well 1G of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate1["G1"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2A of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate1["A2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate1["B2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["C2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2E of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate1["E2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate1["F2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 1 stock 1 (A1 of reservoir) into well 2G of first plate *V = 484 microL to enable a 1 in 10 serial dilution into well 4B and then 4G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate1["G2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3A of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate1["A3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3B of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate1["B3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3C of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A1"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate1["C3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3D of first plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A1"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate1["D3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A1"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate1["D3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3E of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A1"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate1["E3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A1"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["E3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3F of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A1"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate1["F3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A1"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["F3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 1 stock 1 (A1 of reservoir) into well 3G of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A1"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 18, location = fplate1["G3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #transfer 400 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5A of first plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A2"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate1["A5"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A2"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate1["A5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A2"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate1["B5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["B5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C5"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D5"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D5"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5E of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate1["E5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate1["F5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 1 stock 2 (A2 of reservoir) into well 5G of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate1["G5"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6A of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate1["A6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate1["B6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["C6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6E of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate1["E6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate1["F6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 1 stock 2 (A2 of reservoir) into well 6G of first plate *V = 484 microL to enable a 1 in 10 serial dilution into well 8B and then 8G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate1["G6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7A of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate1["A7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7B of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate1["B7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7C of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A2"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate1["C7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7D of first plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A2"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate1["D7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A2"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate1["D7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7E of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A2"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate1["E7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A2"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["E7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7F of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A2"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate1["F7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A2"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["F7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 1 stock 2 (A2 of reservoir) into well 7G of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A2"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 18, location = fplate1["G7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #transfer 400 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9A of first plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A3"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate1["A9"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A3"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate1["A9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A3"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate1["B9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["B9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C9"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate1["C9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D9"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D9"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9E of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate1["E9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate1["F9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 1 stock 3 (A3 of reservoir) into well 9G of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate1["G9"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10A of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate1["A10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10B of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate1["B10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10C of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate1["C10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10D of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate1["D10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10E of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate1["E10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10F of first plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate1["F10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 1 stock 3 (A3 of reservoir) into well 10G of first plate *V = 484 microL to enable a 1 in 10 serial dilution into well 12B and then 12G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate1["G10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 1 stock 2 (A3 of reservoir) into well 11A of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate1["A11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11B of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate1["B11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11C of first plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A3"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate1["C11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11D of first plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A3"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate1["D11"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A3"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate1["D11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11E of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A3"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 11, location = fplate1["E11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A3"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["E11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11F of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A3"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 11, location = fplate1["F11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A3"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate1["F11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 1 stock 3 (A3 of reservoir) into well 11G of first plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A3"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 18, location = fplate1["G11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #transfer 400 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1A of second plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A6"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate2["A1"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A6"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate2["A1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A6"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate2["B1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["B1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C1"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D1"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D1"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1E of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate2["E1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate2["F1"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 2 stock 1 (A6 of reservoir) into well 1G of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate2["G1"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2A of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate2["A2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate2["B2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["C2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2E of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate2["E2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate2["F2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 2 stock 1 (A6 of reservoir) into well 2G of second plate *V = 484 microL to enable a 1 in 10 serial dilution into well 4B and then 4G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate2["G2"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3A of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate2["A3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3B of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate2["B3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3C of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 4E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A6"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate2["C3"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3D of second plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A6"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate2["D3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A6"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate2["D3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3E of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A6"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate2["E3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A6"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["E3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3F of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A6"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate2["F3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A6"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["F3"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 2 stock 1 (A6 of reservoir) into well 3G of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A6"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 18, location = fplate2["G3"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #transfer 400 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5A of second plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A7"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate2["A5"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A7"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate2["A5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A7"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate2["B5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["B5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C5"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D5"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D5"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5E of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate2["E5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate2["F5"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 2 stock 2 (A7 of reservoir) into well 5G of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate2["G5"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6A of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate2["A6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate2["B6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["C6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6E of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate2["E6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate2["F6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 2 stock 2 (A7 of reservoir) into well 6G of second plate *V = 484 microL to enable a 1 in 10 serial dilution into well 8B and then 8G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate2["G6"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7A of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate2["A7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7B of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate2["B7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7C of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 8E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A7"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate2["C7"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7D of second plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A7"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate2["D7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A7"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate2["D7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7E of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A7"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate2["E7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A7"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["E7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7F of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A7"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 11, location = fplate2["F7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A7"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["F7"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 2 stock 2 (A7 of reservoir) into well 7G of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A7"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 18, location = fplate2["G7"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #transfer 400 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9A of second plate
    P300single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P300single.aspirate(volume = 200, location = reservoir["A8"].bottom(z=3), rate = 0.22) #rate is fraction of default rate. For P300 single default rate stated as 46.43 uL/s on ProtocolDesigner. Required aspiration rate 20 uL/s = 0.43 x 46.4. However, OT2 app says that with 0.43 it is aspirating at a rate of 39.9298 uL/s. Subsequently, rate has been changed to 1/2 of 0.43 = 0.22.
    P300single.dispense(volume = 200, location = fplate2["A9"], rate = 0.13) #default rate for P300 single 92.86 uL/s. required dispensing rate 12 uL/s = 0.13 x 92.8. 
    P300single.blow_out() #protocol here is OK with blow out in the dispense command, but OT2 app doesn't like it, so written out in a separate command
    P300single.touch_tip()
    P300single.aspirate(volume = 200, location = reservoir["A8"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 200, location = fplate2["A9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 360 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A8"].bottom(z=3), rate = 0.22) 
    P300single.dispense(volume = 180, location = fplate2["B9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()
    P300single.aspirate(volume = 180, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["B9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 340 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 170, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C9"], rate = 0.13)
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 170, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 170, location = fplate2["C9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 320 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D9"], rate = 0.13) 
    P300single.blow_out() 
    P300single.touch_tip()
    P300single.aspirate(volume = 160, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D9"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 300 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9E of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 300, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 300, location = fplate2["E9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 280 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 280, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 280, location = fplate2["F9"], rate = 0.13) 
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 240 uL of surfactant 2 stock 3 (A8 of reservoir) into well 9G of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 240, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 240, location = fplate2["G9"], rate = 0.13)  
    P300single.blow_out() 
    P300single.touch_tip()

    #transfer 220 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10A of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 220, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 220, location = fplate2["A10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 200 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10B of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 200, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 200, location = fplate2["B10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 180 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10C of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 180, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 180, location = fplate2["C10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 160 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10D of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 160, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 160, location = fplate2["D10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 154 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10E of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12A
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 154, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 154, location = fplate2["E10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 120 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10F of second plate
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 120, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 120, location = fplate2["F10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 121 uL of surfactant 2 stock 3 (A8 of reservoir) into well 10G of second plate *V = 484 microL to enable a 1 in 10 serial dilution into well 12B and then 12G
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 121, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 121, location = fplate2["G10"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 88 uL of surfactant 2 stock 2 (A8 of reservoir) into well 11A of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12C
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 88, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 88, location = fplate2["A11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 66 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11B of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12D
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 66, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 66, location = fplate2["B11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #transfer 44 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11C of second plate *V = 440 microL to enable a 1 in 10 serial dilution into well 12E
    #no pick up tip - keeping the tip from the previous step
    P300single.aspirate(volume = 44, location = reservoir["A8"].bottom(z=3), rate = 0.22)
    P300single.dispense(volume = 44, location = fplate2["C11"], rate = 0.13)
    P300single.blow_out()
    P300single.touch_tip()

    #dispose of pipette tip
    P300single.drop_tip()

    #transfer 30 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11D of second plate
    P20single.pick_up_tip() #bracket with nothing inside means the next available tip as per default
    P20single.aspirate(volume = 15, location = reservoir["A8"].bottom(z=3), rate = 0.27) #rate is fraction of default rate. for P20, default = 3.78 uL/s. I want rate 2 uL/s = 0.54 x 3.7. However, OT2 app says that with 0.54 it is aspirating at a rate of 4.0824 uL/s. Subsequently, rate has been changed to 1/2 of 0.54 = 0.27.
    P20single.dispense(volume = 15, location = fplate2["D11"], rate = 0.16) #rate is fraction of default rate. for P20, default = 7.56 uL/s. I want rate 1.2 uL/s = 0.16 x 7.56
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 15, location = reservoir["A8"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 15, location = fplate2["D11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11E of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A8"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 11, location = fplate2["E11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A8"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["E11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 22 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11F of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 11, location = reservoir["A8"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 11, location = fplate2["F11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()
    P20single.aspirate(volume = 11, location = reservoir["A8"].bottom(z=3), rate = 0.27) 
    P20single.dispense(volume = 11, location = fplate2["F11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #transfer 18 uL of surfactant 2 stock 3 (A8 of reservoir) into well 11G of second plate
    #no pick up tip - keeping the tip from the previous step
    P20single.aspirate(volume = 18, location = reservoir["A8"].bottom(z=3), rate = 0.27)
    P20single.dispense(volume = 18, location = fplate2["G11"], rate = 0.16)
    P20single.blow_out()
    P20single.touch_tip()

    #dispose of pipette tip
    P20single.drop_tip()

    #3.b water/diluent/HEPES

    #transfer 400 uL of water/diluent (A4 of reservoir) into wells 1-12H of first and second plate

    #single code for all wells of same volume
    #the code for each plate has to be written separately
    #first plate
    #a list has to be written for the destination wells
    dest_wells1_H = ["H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9", "H10", "H11", "H12"]
    P300single.transfer(volume = 200, source = reservoir["A4"].bottom(z=3), dest = [fplate1[well].bottom(z=1) for well in dest_wells1_H], 
                        new_tip = "once", blow_out = True, blowout_location = "destination well", touch_tip = True) #rate not written as default 46.4 uL/s ok for water
    #new_tip = "once" means that a new tip is picked up only once for the first transfer, and the same tip is reused for all transfers.
    P300single.transfer(volume = 200, source = reservoir["A4"].bottom(z=3), dest = [fplate1[well].bottom(z=1) for well in dest_wells1_H],
                         blow_out = True, blowout_location = "destination well", touch_tip = True)
    #new_tip = "never" means that a new tip is not picked up and the same tip is reused for all transfers, however OT2 app doesn't like it
    #so new_tip removed in second step and in the next command for second plate

    #second plate
    #a list has to be written for the destination wells
    dest_wells2_H = ["H1", "H2", "H3", "H4", "H5", "H6", "H7", "H8", "H9", "H10", "H11", "H12"]
    P300single.transfer(volume = 200, source = reservoir["A4"].bottom(z=3), dest = [fplate2[well].bottom(z=1) for well in dest_wells2_H], 
                        blow_out = True, blowout_location = "destination well", touch_tip = True) #rate not written as default 46.4 uL/s ok for water
    P300single.transfer(volume = 200, source = reservoir["A4"].bottom(z=3), dest = [fplate2[well].bottom(z=1) for well in dest_wells2_H], 
                        blow_out = True, blowout_location = "destination well", touch_tip = True) #rate not written as default 46.4 uL/s ok for water
    
    #transfer of water/diluent (A4 of reservoir) into wells 1B - 3G of first plate (first replicate)
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A4 of reservoir) into wells 1B-1G of first plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A4"].bottom(z=3),
        dest = fplate1.wells("B1", "C1", "D1", "E1", "F1", "G1"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A4 of reservoir) into wells 2A-2G of first plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A4"].bottom(z=3),
        dest = fplate1.wells("A2", "B2", "C2", "D2", "E2", "F2", "G2"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A4 of reservoir) into wells 3A-3G of first plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A4"].bottom(z=3),
        dest = fplate1.wells("A3", "B3", "C3", "D3", "E3", "F3", "G3"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of water/diluent (A4/A5 of reservoir) into wells 5B - 7G of first plate (second replicate)
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A4 of reservoir) into wells 5B-5G of first plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A4"].bottom(z=3),
        dest = fplate1.wells("B5", "C5", "D5", "E5", "F5", "G5"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A5 of reservoir) into wells 6A-6G of first plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A5"].bottom(z=3),
        dest = fplate1.wells("A6", "B6", "C6", "D6", "E6", "F6", "G6"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A5 of reservoir) into wells 7A-7G of first plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A5"].bottom(z=3),
        dest = fplate1.wells("A7", "B7", "C7", "D7", "E7", "F7", "G7"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of water/diluent (A5 of reservoir) into wells 9B - 11G of first plate (third replicate)
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A5 of reservoir) into wells 9B-9G of first plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A5"].bottom(z=3),
        dest = fplate1.wells("B9", "C9", "D9", "E9", "F9", "G9"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A5 of reservoir) into wells 10A-10G of first plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A5"].bottom(z=3),
        dest = fplate1.wells("A10", "B10", "C10", "D10", "E10", "F10", "G10"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A5 of reservoir) into wells 11A-11G of first plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A5"].bottom(z=3),
        dest = fplate1.wells("A11", "B11", "C11", "D11", "E11", "F11", "G11"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of water/diluent (A9 of reservoir) into wells 1B - 3G of second plate (first replicate)    
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A9 of reservoir) into wells 1B-1G of second plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A9"].bottom(z=3),
        dest = fplate2.wells("B1", "C1", "D1", "E1", "F1", "G1"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A9 of reservoir) into wells 2A-2G of second plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A9"].bottom(z=3),
        dest = fplate2.wells("A2", "B2", "C2", "D2", "E2", "F2", "G2"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A9 of reservoir) into wells 3A-3G of second plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A9"].bottom(z=3),
        dest = fplate2.wells("A3", "B3", "C3", "D3", "E3", "F3", "G3"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of water/diluent (A9/A10 of reservoir) into wells 5B - 7G of second plate (second replicate)
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A9 of reservoir) into wells 5B-5G of second plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A9"].bottom(z=3),
        dest = fplate2.wells("B5", "C5", "D5", "E5", "F5", "G5"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A9 of reservoir) into wells 6A-6G of second plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A9"].bottom(z=3),
        dest = fplate2.wells("A6", "B6", "C6", "D6", "E6", "F6", "G6"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A10 of reservoir) into wells 7A-7G of second plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A10"].bottom(z=3),
        dest = fplate2.wells("A7", "B7", "C7", "D7", "E7", "F7", "G7"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of water/diluent (A10 of reservoir) into wells 9B - 11G of second plate (third replicate)
    #transfer of 40, 60, 80, 100, 120 and 160 uL of water/diluent (A10 of reservoir) into wells 9B-9G of first plate
    P300single.transfer(
        volume = [40, 60, 80, 100, 120, 160],
        source = reservoir["A10"].bottom(z=3),
        dest = fplate2.wells("B9", "C9", "D9", "E9", "F9", "G9"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True) #in mix_after, first number is how many times, second number is mixing volume in uL
    
    #transfer of 180, 200, 220, 240, 286, 280 and 363 uL of water/diluent (A10 of reservoir) into wells 10A-10G of second plate
    P300single.transfer(
        volume = [180, 200, 220, 240, 286, 280, 363],
        source = reservoir["A10"].bottom(z=3),
        dest = fplate2.wells("A10", "B10", "C10", "D10", "E10", "F10", "G10"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 352, 374, 396, 370, 378, 418 and 382 uL of water/diluent (A10 of reservoir) into wells 11A-11G of second plate
    P300single.transfer(
        volume = [352, 374, 396, 370, 378, 418, 382],
        source = reservoir["A10"].bottom(z=3),
        dest = fplate2.wells("A11", "B11", "C11", "D11", "E11", "F11", "G11"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #at this point, first three columns of each plate for all three replicates are done

    #the remaining fourth column will be done below

    #3.c serial dilution from wells with 440/484 uL to fourth columns of each replicate of each plate

    #first plate

    #transfer of 40 uL of more concentrated surfactant from wells 2E, 3A, 3B, 3C and 3F of first plate to wells 4A, 4C, 4D, 4E, 4F and 4G of first plate - first replicate
    P20single.transfer(
        volume = 40,
        source = fplate1.wells("E2", "A3", "B3", "C3", "F3"),
        dest = fplate1.wells("A4", "C4", "D4", "E4", "F4"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 40 uL of more concentrated surfactant from wells 6E, 7A, 7B, 7C and 7F of first plate to wells 8A, 8C, 8D, 8E, 8F and 8G of first plate - second replicate
    P20single.transfer(
        volume = 40,
        source = fplate1.wells("E6", "A7", "B7", "C7", "F7"),
        dest = fplate1.wells("A8", "C8", "D8", "E8", "F8"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 40 uL of more concentrated surfactant from wells 10E, 11A, 11B, 11C and 11F of first plate to wells 12A, 12C, 12D, 12E, 12F and 12G of first plate - third replicate
    P20single.transfer(
        volume = 40,
        source = fplate1.wells("E10", "A11", "B11", "C11", "F11"),
        dest = fplate1.wells("A12", "C12", "D12", "E12", "F12"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)

    #transfer of 44 uL of more concentrated surfactant from wells 2G, 6G and 10G of first plate to wells 4B, 8B and 12B of first plate - all replicates
    P300single.transfer(
        volume = 44,
        source = fplate1.wells("G2", "G6", "G10"),
        dest = fplate1.wells("B4", "B8", "B12"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #second plate
    
    #transfer of 40 uL of more concentrated surfactant from wells 2E, 3A, 3B, 3C and 3F of second plate to wells 4A, 4C, 4D, 4E, 4F and 4G of second plate - first replicate
    P20single.transfer(
        volume = 40,
        source = fplate2.wells("E2", "A3", "B3", "C3", "F3"),
        dest = fplate2.wells("A4", "C4", "D4", "E4", "F4"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 40 uL of more concentrated surfactant from wells 6E, 7A, 7B, 7C and 7F of second plate to wells 8A, 8C, 8D, 8E, 8F and 8G of second plate - second replicate
    P20single.transfer(
        volume = 40,
        source = fplate2.wells("E6", "A7", "B7", "C7", "F7"),
        dest = fplate2.wells("A8", "C8", "D8", "E8", "F8"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 40 uL of more concentrated surfactant from wells 10E, 11A, 11B, 11C and 11F of second plate to wells 12A, 12C, 12D, 12E, 12F and 12G of second plate - third replicate
    P20single.transfer(
        volume = 40,
        source = fplate2.wells("E10", "A11", "B11", "C11", "F11"),
        dest = fplate2.wells("A12", "C12", "D12", "E12", "F12"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)

    #transfer of 44 uL of more concentrated surfactant from wells 2G, 6G and 10G of second plate to wells 4B, 8B and 12B of second plate - all replicates
    P300single.transfer(
        volume = 44,
        source = fplate2.wells("G2", "G6", "G10"),
        dest = fplate2.wells("B4", "B8", "B12"),
        new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #3.d water/diluent to fourth columns of each replicate of each plate

    #first plate

    #transfer of 360 uL of water/diluent (A11 of reservoir) into wells 4A, 4C-4G of first plate - first replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A11"].bottom(z=3),
        dest = fplate1.wells("A4", "C4", "D4", "E4", "F4", "G4"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 360 uL of water/diluent (A11 of reservoir) into wells 8A, 8C-8G of first plate - second replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A11"].bottom(z=3),
        dest = fplate1.wells("A8", "C8", "D8", "E8", "F8", "G8"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 360 uL of water/diluent (A11 of reservoir) into wells 12A, 12C-12G of first plate - third replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A11"].bottom(z=3),
        dest = fplate1.wells("A12", "C12", "D12", "E12", "F12", "G12"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 396 uL of water/diluent (A11 of reservoir) into wells 4B, 8B and 12B of first plate - all replicates
    P300single.transfer(
        volume = 396,
        source = reservoir["A11"].bottom(z=3),
        dest = fplate1.wells("B4", "B8", "B12"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #second plate

    #transfer of 360 uL of water/diluent (A12 of reservoir) into wells 4A, 4C-4G of second plate - first replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A12"].bottom(z=3),
        dest = fplate2.wells("A4", "C4", "D4", "E4", "F4", "G4"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 360 uL of water/diluent (A12 of reservoir) into wells 8A, 8C-8G of second plate - second replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A12"].bottom(z=3),
        dest = fplate2.wells("A8", "C8", "D8", "E8", "F8", "G8"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 360 uL of water/diluent (A12 of reservoir) into wells 12A, 12C-12G of second plate - third replicate
    P300single.transfer(
        volume = 360,
        source = reservoir["A12"].bottom(z=3),
        dest = fplate2.wells("A12", "C12", "D12", "E12", "F12", "G12"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #transfer of 396 uL of water/diluent (A12 of reservoir) into wells 4B, 8B and 12B of second plate - all replicates
    P300single.transfer(
        volume = 396,
        source = reservoir["A12"].bottom(z=3),
        dest = fplate2.wells("B4", "B8", "B12"),
        mix_after = (3, 300), new_tip = "always", blow_out = True, blowout_location = "destination well", touch_tip = True)
    
    #protocol completed
    #print statement to indicate protocol completion
    protocol.comment("☀️🌼🌹")