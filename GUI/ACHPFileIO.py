from CoolProp.CoolProp import PropsSI
from ACHP.Cycle import DXCycleClass,SecondaryCycleClass
from math import pi

# GUI fin-type names -> ACHP FinsType
FIN_TYPES = {'Wavy Lanced': 'WavyLouveredFins'}

# GUI secondary-fluid names -> (CoolProp INCOMP fluid, mass fraction or None for pure fluids)
SEC_FLUIDS = {
    'Water': ('Water', None),
    'EG-20%': ('MEG', 0.20),
    'EG-30%': ('MEG', 0.30),
    'HC-10': ('HC10', None),
    'PG-20%': ('MPG', 0.20),
    'PG-30%': ('MPG', 0.30),
    'Methanol-10%': ('MMA', 0.10),
    'Methanol-20%': ('MMA', 0.20),
    'Methanol-30%': ('MMA', 0.30),
    'Methanol-40%': ('MMA', 0.40),
    'NH3/H2O-10%': ('MAM', 0.10),
    'NH3/H2O-20%': ('MAM', 0.20),
}

# Geometry for refrigerant lines the GUI has no fields for (as in the example cycles)
_UNUSED_LINE = {'L': 0.3, 'k_tube': 0.19, 't_insul': 0, 'k_insul': 0.036, 'T_air': 297,
                'h_air': 1e-10, 'LineSetOption': 'Off'}

def _f(ctrl):
    return float(ctrl.GetValue())

def _i(ctrl):
    return int(float(ctrl.GetValue()))

def _kPa(ctrl):
    """Pressure fields in the GUI are in kPa; ACHP works in Pa"""
    return 1000.0*_f(ctrl)

def SecondaryFluidString(GUI_name):
    """CoolProp fluid string, e.g. 'INCOMP::MEG-20%', for a GUI secondary-fluid name"""
    fluid, frac = SEC_FLUIDS[GUI_name]
    return 'INCOMP::' + fluid + ('' if frac is None else '-%g%%' % (frac*100))

def setField(Cycle,fieldName,value):
    """Set a dotted attribute path, e.g. setField(Cycle, 'Evaporator.DT_sh', 5)"""
    S=Cycle
    fields=fieldName.split('.')
    for field in fields[:-1]:
        S=getattr(S,field)
    setattr(S,fields[-1],value)

def _set_common(Cycle, GUI):
    """Cycle-level settings that must be set before Cycle.Update()"""
    Cycle.Verbosity = 0
    Cycle.Mode = 'AC' if GUI.radCycleMode.GetStringSelection()=='Cooling Mode' else 'HP'
    Cycle.ImposedVariable = 'Charge' if GUI.optCycleCharge.GetValue() else 'Subcooling'
    Cycle.DT_sc_target = _f(GUI.txtCycleSubcooling)
    Cycle.Charge_target = _f(GUI.txtCycleCharge)
    Cycle.Ref = str(GUI.cmbRefrigerant.GetValue())
    Cycle.Backend = 'HEOS'
    Cycle.Oil = 'POE32'
    Cycle.shell_pressure = 'low-pressure'
    Cycle.EvapSolver = 'Moving-Boundary'
    Cycle.EvapType = 'Fin-tube'
    Cycle.CondSolver = 'Moving-Boundary'
    Cycle.CondType = 'Fin-tube'
    Cycle.ParaPath = GUI.txtParaPath.GetValue()

def _set_charge_correction(Cycle):
    """No charge correction (must be set after Cycle.Update())"""
    Cycle.ChargeMethod = 'One-point'
    Cycle.C = 0
    Cycle.K = 0
    Cycle.w_ref = 0

def _set_compressor(Cycle, GUI):
    Cycle.Compressor.Update(
        M=[_f(getattr(GUI,'txtCompM%d' % i)) for i in range(1,11)],
        P=[_f(getattr(GUI,'txtCompP%d' % i)) for i in range(1,11)],
        Ref=Cycle.Ref,
        Oil=Cycle.Oil,
        shell_pressure=Cycle.shell_pressure,
        fp=_f(GUI.txtCompfp),
        Vdot_ratio=_f(GUI.txtCompVdot_ratio),
        V_oil_sump=0,
        Verbosity=0,
    )

def _set_coil(HX, GUI, prefix):
    """
    Copy one fin-and-tube coil from the GUI. prefix is 'Condenser' for the
    outdoor-coil fields or 'CoolingCoil' for the indoor-coil fields.
    """
    def ctrl(name):
        return getattr(GUI, 'txt'+prefix+name)
    Air=HX.Fins.Air
    Air.Vdot_ha = _f(ctrl('AirVdot'))
    Air.Tdb = _f(ctrl('AirTdb'))
    Air.Tmean = Air.Tdb
    Air.p = _kPa(ctrl('Airp'))
    Air.RH = _f(ctrl('AirRH'))
    Air.RHmean = Air.RH
    Air.FanPower = _f(ctrl('Power'))
    Tubes=HX.Fins.Tubes
    Tubes.NTubes_per_bank = _i(ctrl('TubesNtubes'))
    Tubes.Nbank = _i(ctrl('TubesNbank'))
    Tubes.Ncircuits = _i(ctrl('TubesNcircuit'))
    Tubes.Ltube = _f(ctrl('TubesL'))
    Tubes.OD = _f(ctrl('TubesOD'))
    Tubes.ID = _f(ctrl('TubesID'))
    Tubes.Pl = _f(ctrl('TubesPl'))
    Tubes.Pt = _f(ctrl('TubesPt'))
    Tubes.kw = 237  # tube wall conductivity [W/m-K]; the GUI has no field for it
    Fins=HX.Fins.Fins
    Fins.FPI = _f(ctrl('FinFPI'))
    Fins.Pd = _f(ctrl('Finpd'))
    Fins.xf = _f(ctrl('Finxf'))
    Fins.t = _f(ctrl('Fint'))
    Fins.k_fin = _f(ctrl('Fink'))
    HX.FinsType = FIN_TYPES.get(getattr(GUI,'cmb'+prefix+'FinType').GetValue(), 'WavyLouveredFins')
    HX.Verbosity = 0

def _set_lineset(LineSet, GUI, OD, ID):
    LineSet.Update(
        L=_f(GUI.txtLineSetL),
        k_tube=_f(GUI.txtLineSetTubek),
        t_insul=_f(GUI.txtLineSetInsult),
        k_insul=_f(GUI.txtLineSetInsulk),
        T_air=_f(GUI.txtLineSetT_air),
        h_air=_f(GUI.txtLineSeth_air),
        LineSetOption='On',
    )
    LineSet.OD = OD
    LineSet.ID = ID

def _set_unused_lineset(LineSet, OD=0.009525, ID=0.007986):
    LineSet.Update(**_UNUSED_LINE)
    LineSet.OD = OD
    LineSet.ID = ID

def GUI2DXCycleInputs(GUI):
    Cycle=DXCycleClass()
    _set_common(Cycle, GUI)
    Cycle.CycleType='DX'
    Cycle.Update()
    _set_charge_correction(Cycle)
    _set_compressor(Cycle, GUI)

    # The "Condenser" fields describe the outdoor coil and the "CoolingCoil"
    # fields the indoor coil; their roles swap in heating mode
    if Cycle.Mode=='AC':
        _set_coil(Cycle.Condenser, GUI, 'Condenser')
        _set_coil(Cycle.Evaporator, GUI, 'CoolingCoil')
    else:
        _set_coil(Cycle.Evaporator, GUI, 'Condenser')
        _set_coil(Cycle.Condenser, GUI, 'CoolingCoil')
    Cycle.Evaporator.DT_sh = _f(GUI.txtCycleDTsh)

    # Superheat is imposed directly
    Cycle.ExpDev.Update(ExpType='Ideal')

    _set_lineset(Cycle.LineSetLiquid, GUI, _f(GUI.txtLineSetOD_supply), _f(GUI.txtLineSetID_supply))
    _set_lineset(Cycle.LineSetSuction, GUI, _f(GUI.txtLineSetOD_return), _f(GUI.txtLineSetID_return))
    _set_unused_lineset(Cycle.LineSetDischarge)
    return Cycle

def CycleOutputs2GUI(GUI,Cycle):
    
    ## These outputs are common to both DX and Secondary Loop systems
    GUI.txtCycleCOP.SetValue("%0.3f " % Cycle.COP )
    GUI.txtCycleCOPeff.SetValue("%0.3f " % Cycle.COSP )
    GUI.txtCycleChargeOutput.SetValue("%0.3f " % Cycle.Charge )
    GUI.txtCycleTsatCond.SetValue("%0.2f / %0.2f" % (Cycle.Tdew_cond,Cycle.Tdew_cond-273.15) )
    GUI.txtCycleTsatEvap.SetValue("%0.2f / %0.2f" % (Cycle.Tdew_evap,Cycle.Tdew_evap-273.15) )
    
    GUI.txtCompressorhin.SetValue("%0.2f" % (Cycle.Compressor.hin_r ))
    GUI.txtCompressorhout.SetValue("%0.2f" % (Cycle.Compressor.hout_r ))
    GUI.txtCompressoretaoi.SetValue("%0.4f" % (Cycle.Compressor.eta_oi ))
    GUI.txtCompressorPower.SetValue("%0.2f" % (Cycle.Compressor.W ))
    GUI.txtCompressormdot.SetValue("%0.6f" % (Cycle.Compressor.mdot_r ))
    GUI.txtCompressorTin.SetValue("%0.2f / %0.2f" % (Cycle.Compressor.Tin_r,Cycle.Compressor.Tin_r-273.15) )
    GUI.txtCompressorTout.SetValue("%0.2f / %0.2f" % (Cycle.Compressor.Tout_r,Cycle.Compressor.Tout_r-273.15) )
        
    if Cycle.Mode=='AC':
        GUI.txtCondenserQ.SetValue("%0.2f" % (Cycle.Condenser.Q ))
        GUI.txtCondenserQ_superheat.SetValue("%0.2f" % (Cycle.Condenser.Q_superheat ))
        GUI.txtCondenserQ_2phase.SetValue("%0.2f" % (Cycle.Condenser.Q_2phase ))
        GUI.txtCondenserQ_subcool.SetValue("%0.2f" % (Cycle.Condenser.Q_subcool ))
        GUI.txtCondenserCharge.SetValue("%0.5f" % (Cycle.Condenser.Charge ))
        GUI.txtCondenserCharge_superheat.SetValue("%0.5f" % (Cycle.Condenser.Charge_superheat ))
        GUI.txtCondenserCharge_2phase.SetValue("%0.5f" % (Cycle.Condenser.Charge_2phase ))
        GUI.txtCondenserCharge_subcool.SetValue("%0.5f" % (Cycle.Condenser.Charge_subcool ))
        GUI.txtCondenserAirh_a.SetValue("%0.2f" % (Cycle.Condenser.Fins.h_a ))
        GUI.txtCondenserAireta_a.SetValue("%0.4f" % (Cycle.Condenser.Fins.eta_a ))
        GUI.txtCondenserAirA_a.SetValue("%0.2f" % (Cycle.Condenser.Fins.A_a ))
        GUI.txtCondenserAirmdot_a.SetValue("%0.4f" % (Cycle.Condenser.Fins.mdot_da ))
        GUI.txtCondenserAirdP_a.SetValue("%0.4f" % (Cycle.Condenser.Fins.dP_a ))
        GUI.txtCondenserh_superheat.SetValue("%0.2f" % (Cycle.Condenser.h_r_superheat ))
        GUI.txtCondenserh_2phase.SetValue("%0.2f" % (Cycle.Condenser.h_r_2phase ))
        GUI.txtCondenserh_subcool.SetValue("%0.2f" % (Cycle.Condenser.h_r_subcool ))
        GUI.txtCondenserw_superheat.SetValue("%0.3f" % (Cycle.Condenser.w_superheat ))
        GUI.txtCondenserw_2phase.SetValue("%0.3f" % (Cycle.Condenser.w_2phase ))
        GUI.txtCondenserw_subcool.SetValue("%0.3f" % (Cycle.Condenser.w_subcool ))
        GUI.txtCondenserTin_r.SetValue("%0.2f / %0.2f" % (Cycle.Condenser.Tin_r,Cycle.Condenser.Tin_r-273.15 ))
        GUI.txtCondenserTout_r.SetValue("%0.2f / %0.2f" % (Cycle.Condenser.Tout_r,Cycle.Condenser.Tout_r-273.15 ))
        GUI.txtCondenserDP_r.SetValue("%0.3f" % (Cycle.Condenser.DP_r ))
        GUI.txtCondenserDP_r_superheat.SetValue("%0.3f" % (Cycle.Condenser.DP_r_superheat ))
        GUI.txtCondenserDP_r_2phase.SetValue("%0.3f" % (Cycle.Condenser.DP_r_2phase ))
        GUI.txtCondenserDP_r_subcool.SetValue("%0.3f" % (Cycle.Condenser.DP_r_subcool ))
    elif Cycle.Mode=='HP':
        GUI.txtEvaporatorQ.SetValue("%0.2f" % (Cycle.Evaporator.Q ))
        GUI.txtEvaporatorQ_superheat.SetValue("%0.2f" % (Cycle.Evaporator.Q_superheat ))
        GUI.txtEvaporatorQ_2phase.SetValue("%0.2f" % (Cycle.Evaporator.Q_2phase ))
        GUI.txtEvaporatorQ_subcool.SetValue("N/A")
        GUI.txtEvaporatorCharge.SetValue("%0.5f" % (Cycle.Evaporator.Charge ))
        GUI.txtEvaporatorCharge_superheat.SetValue("%0.5f" % (Cycle.Evaporator.Charge_superheat ))
        GUI.txtEvaporatorCharge_2phase.SetValue("%0.5f" % (Cycle.Evaporator.Charge_2phase ))
        GUI.txtEvaporatorCharge_subcool.SetValue("N/A" )
        GUI.txtEvaporatorh_r_superheat.SetValue("%0.2f" % (Cycle.Evaporator.h_r_superheat ))
        GUI.txtEvaporatorh_r_2phase.SetValue("%0.2f" % (Cycle.Evaporator.h_r_2phase ))
        GUI.txtEvaporatorh_r_subcool.SetValue("N/A")
        GUI.txtEvaporatorw_superheat.SetValue("%0.3f" % (Cycle.Evaporator.w_superheat ))
        GUI.txtEvaporatorw_2phase.SetValue("%0.3f" % (Cycle.Evaporator.w_2phase ))
        GUI.txtEvaporatorw_subcool.SetValue("N/A" )
        GUI.txtEvaporatorh_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.h_a ))
        GUI.txtEvaporatoreta_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.eta_a ))
        GUI.txtEvaporatordP_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.dP_a ))
        GUI.txtEvaporatormdot_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.mdot_da ))
        GUI.txtEvaporatorA_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.A_a ))
        GUI.txtEvaporatorSHR.SetValue("%0.3f" % (Cycle.Evaporator.SHR ))
        GUI.txtEvaporatorfdry_2phase.SetValue("%0.3f" % (Cycle.Evaporator.fdry_2phase ))
        GUI.txtEvaporatorfdry_superheat.SetValue("%0.3f" % (Cycle.Evaporator.fdry_superheat ))
        GUI.txtEvaporatorTout_a.SetValue("%0.2f / %0.2f" % (Cycle.Evaporator.Tout_a,Cycle.Evaporator.Tout_a-273.15 ))
        GUI.txtEvaporatorDP_r.SetValue("%0.3f" % (Cycle.Evaporator.DP_r ))
        GUI.txtEvaporatorDP_r_superheat.SetValue("%0.3f" % (Cycle.Evaporator.DP_r_superheat ))
        GUI.txtEvaporatorDP_r_2phase.SetValue("%0.3f" % (Cycle.Evaporator.DP_r_2phase ))
        GUI.txtEvaporatorDP_r_subcool.SetValue("N/A" )
        
    
    # The GUI's supply/return line set is the refrigerant liquid/suction line in a DX
    # system and the secondary-fluid loop in a secondary-loop system
    if Cycle.CycleType=='DX':
        Supply, Return = Cycle.LineSetLiquid, Cycle.LineSetSuction
    else:
        Supply, Return = Cycle.LineSetSupply, Cycle.LineSetReturn
    GUI.txtLineSetSupplyOutputsQ.SetValue("%0.3f" % (Supply.Q ))
    GUI.txtLineSetSupplyOutputsDP.SetValue("%0.3f" % (Supply.DP ))
    GUI.txtLineSetSupplyOutputsRe.SetValue("%0.3f" % (Supply.Re_fluid ))
    GUI.txtLineSetSupplyOutputsh.SetValue("%0.3f" % (Supply.h_fluid ))
    GUI.txtLineSetSupplyOutputsCharge.SetValue("%0.3f" % (Supply.Charge ))
    GUI.txtLineSetSupplyOutputsTin.SetValue("%0.2f / %0.2f" % (Supply.Tin,Supply.Tin-273.15 ))
    GUI.txtLineSetSupplyOutputsTout.SetValue("%0.2f / %0.2f" % (Supply.Tout,Supply.Tout-273.15 ))
    
    GUI.txtLineSetReturnOutputsQ.SetValue("%0.3f" % (Return.Q ))
    GUI.txtLineSetReturnOutputsDP.SetValue("%0.3f" % (Return.DP ))
    GUI.txtLineSetReturnOutputsRe.SetValue("%0.3f" % (Return.Re_fluid ))
    GUI.txtLineSetReturnOutputsh.SetValue("%0.3f" % (Return.h_fluid ))
    GUI.txtLineSetReturnOutputsCharge.SetValue("%0.3f" % (Return.Charge ))
    GUI.txtLineSetReturnOutputsTin.SetValue("%0.2f / %0.2f" % (Return.Tin,Return.Tin-273.15 ))
    GUI.txtLineSetReturnOutputsTout.SetValue("%0.2f / %0.2f" % (Return.Tout,Return.Tout-273.15 ))
        
    if Cycle.CycleType=='DX':
        GUI.txtCycleSHR.SetValue("%0.4f" % (Cycle.Evaporator.SHR ))
        GUI.txtCycleMainFreezeProtection.SetValue("N/A" )
        
        GUI.txtEvaporatorQ.SetValue("%0.2f" % (Cycle.Evaporator.Q ))
        GUI.txtEvaporatorQ_superheat.SetValue("%0.2f" % (Cycle.Evaporator.Q_superheat ))
        GUI.txtEvaporatorQ_2phase.SetValue("%0.2f" % (Cycle.Evaporator.Q_2phase ))
        GUI.txtEvaporatorQ_subcool.SetValue("N/A")
        GUI.txtEvaporatorCharge.SetValue("%0.5f" % (Cycle.Evaporator.Charge ))
        GUI.txtEvaporatorCharge_superheat.SetValue("%0.5f" % (Cycle.Evaporator.Charge_superheat ))
        GUI.txtEvaporatorCharge_2phase.SetValue("%0.5f" % (Cycle.Evaporator.Charge_2phase ))
        GUI.txtEvaporatorCharge_subcool.SetValue("N/A" )
        GUI.txtEvaporatorh_r_superheat.SetValue("%0.2f" % (Cycle.Evaporator.h_r_superheat ))
        GUI.txtEvaporatorh_r_2phase.SetValue("%0.2f" % (Cycle.Evaporator.h_r_2phase ))
        GUI.txtEvaporatorh_r_subcool.SetValue("N/A")
        GUI.txtEvaporatorw_superheat.SetValue("%0.3f" % (Cycle.Evaporator.w_superheat ))
        GUI.txtEvaporatorw_2phase.SetValue("%0.3f" % (Cycle.Evaporator.w_2phase ))
        GUI.txtEvaporatorw_subcool.SetValue("N/A" )
        GUI.txtEvaporatorh_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.h_a ))
        GUI.txtEvaporatoreta_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.eta_a ))
        GUI.txtEvaporatordP_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.dP_a ))
        GUI.txtEvaporatormdot_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.mdot_da ))
        GUI.txtEvaporatorA_a.SetValue("%0.3f" % (Cycle.Evaporator.Fins.A_a ))
        GUI.txtEvaporatorSHR.SetValue("%0.3f" % (Cycle.Evaporator.SHR ))
        GUI.txtEvaporatorfdry_2phase.SetValue("%0.3f" % (Cycle.Evaporator.fdry_2phase ))
        GUI.txtEvaporatorfdry_superheat.SetValue("%0.3f" % (Cycle.Evaporator.fdry_superheat ))
        GUI.txtEvaporatorTout_a.SetValue("%0.2f / %0.2f" % (Cycle.Evaporator.Tout_a,Cycle.Evaporator.Tout_a-273.15 ))
        GUI.txtEvaporatorDP_r.SetValue("%0.3f" % (Cycle.Evaporator.DP_r ))
        GUI.txtEvaporatorDP_r_superheat.SetValue("%0.3f" % (Cycle.Evaporator.DP_r_superheat ))
        GUI.txtEvaporatorDP_r_2phase.SetValue("%0.3f" % (Cycle.Evaporator.DP_r_2phase ))
        GUI.txtEvaporatorDP_r_subcool.SetValue("N/A" )
    
    elif Cycle.CycleType=='Secondary':
        
        GUI.txtCycleSHR.SetValue("%0.4f" % (Cycle.CoolingCoil.SHR ))
        #Freeze protection with secondary working fluid
        try:
            Tf=PropsSI('T_freeze','T',300,'P',101325,SecondaryFluidString(str(GUI.cmbSecFluid.GetValue())))
            GUI.txtCycleMainFreezeProtection.SetValue("%0.2f / %0.2f" % (Tf,Tf-273.15 ))
        except ValueError:  # pure fluids such as water have no freezing-point fit
            GUI.txtCycleMainFreezeProtection.SetValue("N/A")
        
        GUI.txtPumpPower.SetValue("%0.2f" % (Cycle.Pump.W ))
        GUI.txtPumpDP.SetValue("%0.2f" % (Cycle.Pump.DP_g ))
        
        GUI.txtCoolingCoilQ.SetValue("%0.2f" % (Cycle.CoolingCoil.Q ))
        GUI.txtCoolingCoilh_g.SetValue("%0.2f" % (Cycle.CoolingCoil.h_g ))
        GUI.txtCoolingCoilRe_g.SetValue("%0.2f" % (Cycle.CoolingCoil.Re_g ))
        GUI.txtCoolingCoilDP_g.SetValue("%0.2f" % (Cycle.CoolingCoil.DP_g ))
        GUI.txtCoolingCoilTin_g.SetValue("%0.2f / %0.2f" % (Cycle.CoolingCoil.Tin_g,Cycle.CoolingCoil.Tin_g-273.15) )
        GUI.txtCoolingCoilTout_g.SetValue("%0.2f / %0.2f" % (Cycle.CoolingCoil.Tout_g,Cycle.CoolingCoil.Tout_g-273.15) )
        GUI.txtCoolingCoilAirdP_a.SetValue("%0.4f" % (Cycle.CoolingCoil.Fins.dP_a ))
        GUI.txtCoolingCoilAirh_a.SetValue("%0.4f" % (Cycle.CoolingCoil.Fins.h_a ))
        GUI.txtCoolingCoilAireta_a.SetValue("%0.4f" % (Cycle.CoolingCoil.Fins.eta_a ))
        GUI.txtCoolingCoilAirmdot_a.SetValue("%0.4f" % (Cycle.CoolingCoil.Fins.mdot_da ))
        GUI.txtCoolingCoilAirA_a.SetValue("%0.4f" % (Cycle.CoolingCoil.Fins.A_a ))
        GUI.txtCoolingCoilAirf_dry.SetValue("%0.4f" % (Cycle.CoolingCoil.f_dry ))
        GUI.txtCoolingCoilAirSHR.SetValue("%0.4f" % (Cycle.CoolingCoil.SHR ))
        GUI.txtCoolingCoilAirTout.SetValue("%0.2f / %0.2f" % (Cycle.CoolingCoil.Tout_a, Cycle.CoolingCoil.Tout_a-273.15 ))
        
        if Cycle.IHXType=='Coaxial':
            IHX=Cycle.CoaxialIHX
            GUI.txtIHXQ.SetValue("%0.2f" % (IHX.Q ))
            GUI.txtIHXQ_superheat.SetValue("%0.2f" % (IHX.Q_superheat ))
            GUI.txtIHXQ_2phase.SetValue("%0.2f" % (IHX.Q_2phase ))
            GUI.txtIHXQ_subcool.SetValue("%0.2f" % (IHX.Q_subcool ))
            GUI.txtIHXCharge.SetValue("%0.5f" % (IHX.Charge_r))
            GUI.txtIHXCharge_superheat.SetValue("%0.5f" % (IHX.Charge_r_superheat ))
            GUI.txtIHXCharge_2phase.SetValue("%0.5f" % (IHX.Charge_r_2phase ))
            GUI.txtIHXCharge_subcool.SetValue("%0.5f" % (IHX.Charge_r_subcool ))
            GUI.txtIHXh_r_superheat.SetValue("%0.2f" % (IHX.h_r_superheat ))
            GUI.txtIHXh_r_2phase.SetValue("%0.2f" % (IHX.h_r_2phase ))
            GUI.txtIHXh_r_subcool.SetValue("%0.2f" % (IHX.h_r_subcool ))
            GUI.txtIHXw_superheat.SetValue("%0.3f" % (IHX.w_superheat ))
            GUI.txtIHXw_2phase.SetValue("%0.3f" % (IHX.w_2phase ))
            GUI.txtIHXw_subcool.SetValue("%0.3f" % (IHX.w_subcool ))
            GUI.txtIHXTout_r.SetValue("%0.2f / %0.2f" % (IHX.Tout_r,IHX.Tout_r-273.15 ))
            GUI.txtIHXTin_r.SetValue("%0.2f / %0.2f" % (IHX.Tin_r,IHX.Tin_r-273.15 ))
            GUI.txtIHXTout_g.SetValue("%0.2f / %0.2f" % (IHX.Tout_g,IHX.Tout_g-273.15 ))
            GUI.txtIHXTin_g.SetValue("%0.2f / %0.2f" % (IHX.Tin_g,IHX.Tin_g-273.15 ))
            GUI.txtIHXDP_r.SetValue("%0.3f" % (IHX.DP_r ))
            GUI.txtIHXDP_r_superheat.SetValue("%0.3f" % (IHX.DP_r_superheat ))
            GUI.txtIHXDP_r_2phase.SetValue("%0.3f" % (IHX.DP_r_2phase ))
            GUI.txtIHXDP_r_subcool.SetValue("%0.3f" % (IHX.DP_r_subcool ))
            
            GUI.txtIHXh_g.SetValue("%0.2f" % (IHX.h_g))
            GUI.txtIHXRe_g.SetValue("%0.2f" % (IHX.Re_g))
            GUI.txtIHXDP_g.SetValue("%0.2f" % (IHX.DP_g))
        elif Cycle.IHXType=='PHE':
            IHX=Cycle.PHEIHX
            GUI.txtIHXQ.SetValue("%0.2f" % (IHX.Q ))
            GUI.txtIHXQ_superheat.SetValue("%0.2f" % (IHX.Q_superheated_c ))
            GUI.txtIHXQ_2phase.SetValue("%0.2f" % (IHX.Q_2phase_c ))
            GUI.txtIHXQ_subcool.SetValue("%0.2f" % (IHX.Q_subcooled_c ))
            GUI.txtIHXCharge.SetValue("%0.5f" % (IHX.Charge_c))
            GUI.txtIHXCharge_superheat.SetValue("%0.5f" % (IHX.Charge_superheated_c ))
            GUI.txtIHXCharge_2phase.SetValue("%0.5f" % (IHX.Charge_2phase_c ))
            GUI.txtIHXCharge_subcool.SetValue("%0.5f" % (IHX.Charge_subcooled_c ))
#            GUI.txtIHXh_r_superheat.SetValue("%0.2f" % (IHX.h_r_superheat ))
#            GUI.txtIHXh_r_2phase.SetValue("%0.2f" % (IHX.h_r_2phase ))
#            GUI.txtIHXh_r_subcool.SetValue("%0.2f" % (IHX.h_r_subcool ))
            GUI.txtIHXw_superheat.SetValue("%0.3f" % (IHX.w_superheated_c ))
            GUI.txtIHXw_2phase.SetValue("%0.3f" % (IHX.w_2phase_c ))
            GUI.txtIHXw_subcool.SetValue("%0.3f" % (IHX.w_subcooled_c ))
            GUI.txtIHXTout_r.SetValue("%0.2f / %0.2f" % (IHX.Tout_c,IHX.Tout_c-273.15 ))
            GUI.txtIHXTin_r.SetValue("%0.2f / %0.2f" % (IHX.Tin_c,IHX.Tin_c-273.15 ))
            GUI.txtIHXTout_g.SetValue("%0.2f / %0.2f" % (IHX.Tout_h,IHX.Tout_h-273.15 ))
            GUI.txtIHXTin_g.SetValue("%0.2f / %0.2f" % (IHX.Tin_h,IHX.Tin_h-273.15 ))
            GUI.txtIHXDP_r.SetValue("%0.3f" % (IHX.DP_c ))
            GUI.txtIHXDP_r_superheat.SetValue("%0.3f" % (IHX.DP_superheated_c ))
            GUI.txtIHXDP_r_2phase.SetValue("%0.3f" % (IHX.DP_2phase_c ))
            GUI.txtIHXDP_r_subcool.SetValue("%0.3f" % (IHX.DP_subcooled_c ))
            GUI.txtIHXDP_g.SetValue("%0.2f" % (IHX.DP_h))
        else:
            raise ValueError('Secondary loop system must have a coaxial or PHE heat exchanger')

def GUI2SecondaryCycleInputs(GUI):
    Cycle=SecondaryCycleClass()
    _set_common(Cycle, GUI)
    Cycle.CycleType='Secondary'
    fluid, frac = SEC_FLUIDS[str(GUI.cmbSecFluid.GetValue())]
    Cycle.SecLoopFluid = fluid
    Cycle.Backend_SLF = 'INCOMP'
    if frac is not None:
        Cycle.MassFrac_SLF = frac
    Cycle.IHXType = 'Coaxial' if GUI.optIHXUseCoaxial.GetValue() else 'PHE'
    Cycle.DT_sh = _f(GUI.txtCycleDTsh)
    Cycle.Update()
    _set_charge_correction(Cycle)
    _set_compressor(Cycle, GUI)

    # Outdoor coil: condenser in cooling mode, evaporator in heating mode
    if Cycle.Mode=='AC':
        _set_coil(Cycle.Condenser, GUI, 'Condenser')
    else:
        _set_coil(Cycle.Evaporator, GUI, 'Condenser')
        Cycle.Evaporator.DT_sh = _f(GUI.txtCycleDTsh)

    # Indoor secondary-fluid-to-air coil
    _set_coil(Cycle.CoolingCoil, GUI, 'CoolingCoil')
    Cycle.CoolingCoil.Update(pin_g=_kPa(GUI.txtPumpp), mdot_g=_f(GUI.txtPumpmdot), Verbosity=0)

    Cycle.Pump.Update(eta=_f(GUI.txtPumpEfficiency), mdot_g=_f(GUI.txtPumpmdot), pin_g=_kPa(GUI.txtPumpp), Verbosity=0)

    if Cycle.IHXType=='Coaxial':
        Cycle.CoaxialIHX.Update(
            ID_i=_f(GUI.txtIHXTubeID),
            OD_i=_f(GUI.txtIHXAnnID),
            ID_o=_f(GUI.txtIHXAnnOD),
            L=_f(GUI.txtIHXLength),
            Conductivity=237,  # tube wall [W/m-K]; the GUI has no field for it
            pin_g=_kPa(GUI.txtPumpp),
            Verbosity=0,
        )
    else:
        params = dict(
            HXType='Plate-HX',
            Bp=_f(GUI.txtIHXPlateBp),
            Lp=_f(GUI.txtIHXPlateLp),
            Nplates=_i(GUI.txtIHXPlateN),
            PlateAmplitude=_f(GUI.txtIHXPlateAmplitude),
            PlateThickness=_f(GUI.txtIHXPlateThickness),
            PlateConductivity=_f(GUI.txtIHXPlateConductivity),
            Rp=1.0,  # surface roughness [microns]; the GUI has no field for it
            PlateWavelength=_f(GUI.txtIHXPlateWavelength),
            InclinationAngle=_f(GUI.txtIHXInclinationAngle)/180.0*pi,
            MoreChannels='Hot' if GUI.radIHXChannelSelect.GetSelection()==0 else 'Cold',
            Verbosity=0,
        )
        # The secondary fluid is the hot stream in cooling mode, the cold stream in heating mode
        params['pin_h' if Cycle.Mode=='AC' else 'pin_c'] = _kPa(GUI.txtPumpp)
        Cycle.PHEIHX.Update(**params)

    # The GUI line set is the secondary-fluid loop; the refrigerant lines are not modelled
    _set_lineset(Cycle.LineSetSupply, GUI, _f(GUI.txtLineSetOD_supply), _f(GUI.txtLineSetID_supply))
    _set_lineset(Cycle.LineSetReturn, GUI, _f(GUI.txtLineSetOD_return), _f(GUI.txtLineSetID_return))
    _set_unused_lineset(Cycle.LineSetLiquid)
    _set_unused_lineset(Cycle.LineSetSuction, OD=0.01905, ID=0.017526)
    _set_unused_lineset(Cycle.LineSetDischarge)
    return Cycle

