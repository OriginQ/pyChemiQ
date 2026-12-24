# -*- coding: UTF-8 -*-
 
"""

============================

    @author       : Deping Huang
    @mail address : hdp@originqc.com
    @date         : 2022-10-20 16:39:17
    @project      : pychemiq
    @source file  : Molecules.py

============================
"""

from pychemiq import (
    Mole,
    QMMMGasteigerOptions,
    set_current_execute_path,
    set_log_levels,
    CCSD
)

import numpy as np
import platform,os

# to find the directory of basis
if "Windows" in platform.platform():
    sep = "\\"
else:
    sep = "/"
path  = os.path.dirname(__file__) + sep 
set_current_execute_path(path)

METHOD_HF        = "HF"
METHOD_QMMM      = "QMMM"        # 电子嵌入：MM 点电荷进单电子哈密顿量
METHOD_GASTEIGER = "QMMMGASTEI"  # 电子嵌入 + Gasteiger 自动给电荷
METHOD_DDCOSMO   = "DDCOSMO"     # ddCOSMO 隐式溶剂化

BOHR2A = 0.529177210903


class Molecules(Mole):
    """Molecules: 分子电子结构 + 三种扩展方法

    QM 部分:
        geometry: atom types and atom coordinates
            geometry = "H 0 0 0,H 0 0 0.74" or
            geometry = ["H 0 0 0", "H 0 0 0.74"]

    电子嵌入（QM/MM，MM 点电荷进 QM 的单电子哈密顿量）:
        molecules = Molecules(geometry, basis, multiplicity,
                              qmmm_geometry="O 3.0 0 0,H 3.8 0.6 0",
                              qmmm_charges=[-0.834, 0.417])

    QMMMGASTEI（MM 区只给几何，电荷由 Gasteiger 方法自动生成）:
        molecules = Molecules(geometry, basis, multiplicity,
                              qmmm_geometry="mm.pdb", qmmm_method="gasteiger")

    ddCOSMO（隐式溶剂化）:
        molecules = Molecules(geometry, basis, multiplicity,
                              solvent_eps=78.3553)

    三者互斥；不传 method 时按 kwargs 自动推断（显式给 qmmm_charges
    就是电子嵌入，只给 qmmm_geometry 就是 Gasteiger）。
    """
    def __init__(self, 
        geometry=None,
        qmmm_geometry=None,
        qmmm_charges=None,
        qmmm_charge_positions=None,
        qmmm_method=None,
        qmmm_charge_weight=1.0,
        qmmm_charge_iters=200,
        qmmm_bohr=False,
        qmmm_charge_c3=8.79,
        qmmm_charge_h1=7.17,
        qmmm_charge_c4=7.98,
        qmmm_charge_o1=17.07,
        qmmm_charge_n3=11.54,
        basis=None,
        multiplicity=None,
        charge=0,
        method=None,
        active = None,
        nfrozen = None,
        filename="",
        diis = "cdiis",
        diis_n = 8,
        diis_thre = 0.01,
        hamiltonian_thre=1e-8,
        mix_scf=0.5,
        hf_iters=1000,
        hf_threshold=1e-10,
        scf_threads=1,
        log_levels=(6, 6),
        print_out=False,
        solvent_eps=None,
        solvent_lmax=6,
        solvent_lebedev_order=17,
        solvent_eta=0.1,
        solvent_radii_scale=1.1,
        directory=None):

        if type(geometry) == type([]):
            geometry = ",".join(geometry)
        if active == None:
            active = [0,0]
        if nfrozen == None:
            nfrozen = 0
        self.active        = active 
        self.nfrozen       = nfrozen
        self.geometry      = geometry
        self.qmmm_geometry = qmmm_geometry
        self.basis         = basis
        self.multiplicity  = multiplicity
        self.charge        = charge
        self.solvent_eps   = solvent_eps
        self.e_diel        = 0.0
        if geometry == None:
            self.argPrintError("geometry")
            self._init_placeholder(basis, charge, multiplicity)
            return 
        if basis == None:
            self.argPrintError("basis")
            self._init_placeholder(basis, charge, multiplicity)
            return
        if multiplicity == None:
            self.argPrintError("multiplicity")
            self._init_placeholder(basis, charge, multiplicity)
            return

        # ---- 方法选择与互斥校验 ----
        self.method = self._resolve_method(
            method, qmmm_method, qmmm_geometry, qmmm_charges,
            qmmm_charge_positions, solvent_eps)

        self.bohr = False
        self.pure = False
        # set log levels
        if type(log_levels) in (list, tuple):
            set_log_levels("", *[int(x) for x in log_levels])
        else:
            set_log_levels("", int(log_levels), int(log_levels))

        Mole.__init__(
            self,geometry,basis,charge,multiplicity,
            self.bohr,self.pure,"","rectangular"
        )
        # SCF 迭代明细（每步 E_elec/RMS(D)/Time(s) 表）输出开关，需在 HF() 前设置
        self.set_print_out(print_out)

        # settings for diis 
        self.setDIIS(diis,diis_n,diis_thre)
        # setting active space
        if self.nfrozen != 0:
            self.active = [0,-1]
            self.setNfrozen(self.nfrozen)
        self.set_active_space(self.active)
        self.set_mix_scf(mix_scf)

        # ---- 三种扩展方法（都要在 HF 之前设置）----
        parts = [p for p in self.method.split("+") if p]
        if METHOD_GASTEIGER in parts:
            self._set_qmmm_gasteiger(
                qmmm_geometry, qmmm_charge_weight, qmmm_charge_iters,
                qmmm_bohr, qmmm_charge_c3, qmmm_charge_h1, qmmm_charge_c4,
                qmmm_charge_o1, qmmm_charge_n3)
        elif METHOD_QMMM in parts:
            self._set_qmmm_point_charges(
                qmmm_geometry, qmmm_charges, qmmm_charge_positions,
                qmmm_charge_weight, qmmm_bohr)
        if METHOD_DDCOSMO in parts:
            # ddCOSMO 隐式溶剂化（溶剂势每轮 SCF 进 Fock）
            self.enable_solvent(float(solvent_eps), int(solvent_lmax),
                                int(solvent_lebedev_order), float(solvent_eta),
                                float(solvent_radii_scale))
            self.solvent_lmax = int(solvent_lmax)
            self.solvent_lebedev_order = int(solvent_lebedev_order)
            self.solvent_eta = float(solvent_eta)
            self.solvent_radii_scale = float(solvent_radii_scale)

        self.set_hamiltonian_thre(hamiltonian_thre)
        self.hf_iters = hf_iters
        self.hf_threshold = hf_threshold
        # SCF/积分的 OpenMP 线程数（默认 1 = 结果可重复；多解体系多线程会换分支）
        self.scf_threads = int(scf_threads) if scf_threads else 0
        self.set_scf_threads(self.scf_threads)
        self.HF(self.hf_iters,self.hf_threshold) 
        if METHOD_DDCOSMO in parts:
            self.e_diel = self.get_ediel()
            self.solvent_eps = self.get_solvent_eps()
        self.molecular_hamiltonian = self.get_hamiltonian()
        self.getAttributes()  
        self.ccsd = None 
          
        return

    # ------------------------------------------------------------------
    # 方法选择
    # ------------------------------------------------------------------
    @staticmethod
    def _resolve_method(method, qmmm_method, qmmm_geometry, qmmm_charges,
                        qmmm_charge_positions, solvent_eps):
        """推断/校验计算方法。返回如 "HF" / "QMMM" / "QMMMGASTEI" /
        "DDCOSMO" / "QMMM+DDCOSMO"。QM/MM（电子嵌入）与 ddCOSMO 可以
        同时开（QM 密度被 MM 电荷极化、溶剂响应跟着变），已数值验证。

        qmmm_method 是 QM/MM 部分的显式选择："gasteiger" 或 "point_charge"
        （不传时按是否给了 qmmm_charges 推断）。
        """
        wants_qmmm = (qmmm_geometry is not None or
                      qmmm_charges is not None or
                      qmmm_charge_positions is not None)
        wants_solvent = solvent_eps is not None

        # ---- QM/MM 部分的类型 ----
        # 推断：给了电荷 -> 电子嵌入（用户自己给电荷）；只给几何 -> Gasteiger
        inferred_kind = None
        if wants_qmmm:
            inferred_kind = (METHOD_QMMM if qmmm_charges is not None
                             else METHOD_GASTEIGER)
        # 显式指定（qmmm_method）优先
        hint_kind = None
        if qmmm_method is not None:
            hint = str(qmmm_method).strip().lower()
            if hint in ("gasteiger", "auto", "gasteiger_charges"):
                hint_kind = METHOD_GASTEIGER
            elif hint in ("point_charge", "point-charge", "electronic",
                          "charges", "qmmm"):
                hint_kind = METHOD_QMMM
            else:
                raise RuntimeError(
                    f"unknown qmmm_method {qmmm_method!r}; "
                    f"please use 'gasteiger' or 'point_charge'")

        if method is None:
            parts = []
            kind = hint_kind or inferred_kind
            if kind is not None:
                parts.append(kind)
            if wants_solvent:
                parts.append(METHOD_DDCOSMO)
            return "+".join(parts) if parts else METHOD_HF

        parts = [p.strip().upper() for p in str(method).split("+") if p.strip()]
        unknown = [p for p in parts
                   if p not in (METHOD_HF, METHOD_QMMM,
                                METHOD_GASTEIGER, METHOD_DDCOSMO)]
        if unknown:
            raise RuntimeError(
                f"unknown method {method!r}; please use HF / QMMM / "
                f"QMMMGASTEI / DDCOSMO (可以用 '+' 组合，如 'QMMM+DDCOSMO')")
        if hint_kind is not None:
            # qmmm_method 显式指定时以它为准
            parts = [p for p in parts
                     if p not in (METHOD_QMMM, METHOD_GASTEIGER)]
            parts.insert(0, hint_kind)
        if METHOD_HF in parts and len(parts) > 1:
            raise RuntimeError("method='HF' cannot be combined with others")
        if METHOD_HF in parts and (wants_qmmm or wants_solvent):
            raise RuntimeError(
                "method='HF' conflicts with qmmm_*/solvent_* arguments")
        if METHOD_QMMM in parts and METHOD_GASTEIGER in parts:
            raise RuntimeError(
                "QMMM (manual charges) and QMMMGASTEI are exclusive")
        if (METHOD_QMMM in parts or METHOD_GASTEIGER in parts) and not wants_qmmm:
            raise RuntimeError(
                "QM/MM needs qmmm_geometry (or qmmm_charge_positions + "
                "qmmm_charges)")
        if METHOD_GASTEIGER in parts:
            if qmmm_geometry is None:
                raise RuntimeError(
                    "QMMMGASTEI needs qmmm_geometry "
                    "(MM region geometry or a .xyz/.pdb file)")
            if qmmm_charges is not None:
                raise RuntimeError(
                    "QMMMGASTEI computes the MM charges itself; "
                    "use method='QMMM' if you want to pass qmmm_charges")
        if METHOD_DDCOSMO in parts and not wants_solvent:
            raise RuntimeError("DDCOSMO needs solvent_eps")
        if METHOD_DDCOSMO not in parts and wants_solvent:
            raise RuntimeError(
                "solvent_eps was given but method does not include "
                "DDCOSMO")
        return "+".join(parts)
    # ------------------------------------------------------------------
    # 电子嵌入（QM/MM 点电荷）
    # ------------------------------------------------------------------
    def _set_qmmm_point_charges(self, geom, charges, positions,
                                weight, bohr):
        """电子嵌入：MM 区点电荷进单电子哈密顿量。

        geom     : MM 区几何（内联字符串 / 字符串列表 / .xyz / .pdb）
        charges  : 点电荷；不给时按老约定成对赋 ±weight
        positions: 直接给坐标（[[x,y,z],...] 或 3N 个数）；与 geom 二选一
        bohr     : 上面的坐标是否为 Bohr（默认 Angstrom）
        """
        self.set_use_qmmm(True)
        self.set_charge_weight(float(weight))

        # 统一成 Angstrom 后再交给 C++（C++ 侧输入一律按 Angstrom）
        scale = BOHR2A if bohr else 1.0

        if geom is not None:
            self.set_qmmm_geoms(self._geometry_in_angstrom(geom, scale))
        else:
            if positions is None:
                raise RuntimeError(
                    "QMMM needs qmmm_geometry or qmmm_charge_positions")
            pos = np.asarray(positions, dtype=float).reshape(-1) * scale
            if pos.size % 3 != 0:
                raise RuntimeError(
                    "qmmm_charge_positions should be 3N numbers")
            self.set_qmmm_charge_positions([float(x) for x in pos])

        n_pos = len(self.get_qmmm_charge_positions()) // 3
        if charges is None:
            # 老约定：前一半 +weight，后一半 -weight
            ch = np.zeros(n_pos)
            half = n_pos // 2
            ch[:half] = float(weight)
            ch[half:2 * half] = -float(weight)
        else:
            ch = np.asarray(charges, dtype=float).reshape(-1)
            if ch.size != n_pos:
                raise RuntimeError(
                    f"qmmm_charges has {ch.size} entries but the MM "
                    f"region has {n_pos} atoms")
            ch = ch * float(weight)
        self.set_qmmm_charges([float(x) for x in ch])

        self.qmmm_charges = list(self.get_qmmm_charges())
        self.qmmm_charge_positions = list(self.get_qmmm_charge_positions())
        return

    @staticmethod
    def _geometry_in_angstrom(geom, scale):
        """把内联 MM 几何的坐标缩放到 Angstrom（bohr 输入时用）。"""
        geom = Molecules._join_geometry(geom)
        if scale == 1.0:
            return geom
        if not any(c in geom for c in " \t\n,"):
            raise RuntimeError(
                "qmmm_bohr=True currently supports inline geometry only "
                "(pass Angstrom coordinates in the file instead)")
        out = []
        for line in geom.replace(";", ",").split(","):
            items = line.split()
            if not items:
                continue
            if len(items) != 4:
                raise RuntimeError(
                    f"bad qmmm geometry line {line!r} "
                    f"(expect \"Element x y z\")")
            out.append("%s %.12f %.12f %.12f" % (
                items[0],
                float(items[1]) * scale,
                float(items[2]) * scale,
                float(items[3]) * scale))
        return ",".join(out)

    # ------------------------------------------------------------------
    # QMMMGASTEI：MM 区电荷自动生成
    # ------------------------------------------------------------------
    def _set_qmmm_gasteiger(self, geom, weight, iters, bohr,
                            c3, h1, c4, o1, n3):
        opt = QMMMGasteigerOptions()
        opt.iters         = int(iters)
        opt.charge_weight = float(weight)
        opt.coord_bohr    = bool(bohr)
        opt.charge_c3     = float(c3)
        opt.charge_h1     = float(h1)
        opt.charge_c4     = float(c4)
        opt.charge_o1     = float(o1)
        opt.charge_n3     = float(n3)
        self.set_qmmm_gasteiger_with_options(
            self._join_geometry(geom), opt)
        self.qmmm_charges = list(self.get_qmmm_charges())
        self.qmmm_charge_positions = list(self.get_qmmm_charge_positions())
        return

    @staticmethod
    def _join_geometry(geom):
        if type(geom) in (list, tuple):
            return ",".join(geom)
        return geom

    def _init_placeholder(self, basis, charge, multiplicity):
        """参数缺失时的占位初始化。

        pybind11 要求 Python 子类的 __init__ 必须调用一次基类 __init__，
        否则会抛 "Mole.__init__() must be called when overriding __init__"。
        这里用 H 原子占位，保持老版本“只告警、不中断”的行为。
        """
        Mole.__init__(
            self, "H 0 0 0",
            basis if basis is not None else "sto-3g",
            charge if charge is not None else 0,
            multiplicity if multiplicity is not None else 1,
            False, False, "", "rectangular"
        )
        return
    def getAttributes(self):
        """
        Docstrings for method getAttributes
        """

        self.n_atoms = self.get_natom()
        self.n_electrons = self.get_electron_num()
        self.hf_energy = self.get_erg_hf()
        self.nuclear_repulsion = self.get_enuc()
        self.canonical_orbitals = self.get_molecular_orbitals()
        self.n_orbitals = self.get_nmo()
        self.n_qubits   = 2*self.get_nmo()
        self.orbital_energies = self.get_orbital_energies()
        self.overlap_integrals = self.get_overlap_matrix()
        self.one_body_integrals = self.get_single_integrals()
        self.two_body_integrals = self._getGFromMatrix()
        return

    def get_attributes(self):
        """
        Docstrings for method get_attributes
        """
        self.getAttributes()
        return  

    def _getGFromMatrix(self):
        """
        Docstrings for method getG
        """
        G = self.get_double_integrals()
        # number of basis functions
        n = self.one_body_integrals.shape[0]
        G = G.reshape((n,n,n,n))
        return G 
    
    def argPrintError(self,err):
        """
        Docstrings for method printError
        """
        print(f"ERROR: Please input {err}!!!!")
        return
    def get_molecular_hamiltonian(self):
        """
        Docstrings for method get_molecular_hamiltonian
        """
        return self.molecular_hamiltonian
    
    def ccsd_init(self):
        """
        Docstrings for method ccsd_init
        """
        mol = CCSD(
            self.geometry,
            self.basis,
            self.charge,
            self.multiplicity,
            self.bohr,
            self.pure,
            "",
            "rectangular"
        )
        mol.run_scf(self.hf_threshold,self.hf_iters) 
        #mol.setActiveSpace(self.active)
        mol.set_active_space(self.active)
        return mol 
    def get_ccsd_energy(self):
        """
        Docstrings for method get_ccsd_energy
        """
        if self.ccsd == None:
            self.ccsd = self.ccsd_init()
            
        return self.ccsd.get_CCSD_energy()
    
    def get_ccsd_init_para(self,excited_level):
        """
        Docstrings for method get_ccsd_init_para
        """
        if excited_level not in ["D","SD"]:
            raise RuntimeError("only D or SD is available")
        if self.ccsd == None:
            self.ccsd = self.ccsd_init()
        return self.ccsd.get_init_para(excited_level,True)
