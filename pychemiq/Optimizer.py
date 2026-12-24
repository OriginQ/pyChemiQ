# -*- coding: UTF-8 -*-
 
"""

============================

    @author       : Deping Huang
    @mail address : hdp@originqc.com
    @date         : 2022-11-01 16:31:28
    @project      : pychemiq
    @source file  : Optimizer.py

============================
"""


from pychemiq import OptimizerFactory
import numpy as np
import sys
from time import time

DEF_NELDER_MEAD      = "Nelder-Mead"
DEF_POWELL           = "Powell"
DEF_COBYLA           = "COBYLA"
DEF_LBFGSB           = "L-BFGS-B"
DEF_SLSQP            = "SLSQP"
DEF_GRADIENT_DESCENT = "Gradient-Descent"
DEF_LEARNING_RATE    = "learning_rate"


def vqe_solver(
            method=DEF_NELDER_MEAD, 
            ansatz=None,
            pauli=None,
            init_para = None,
            chemiq=None,
            pauli_group="none",
            Learning_rate = 0.1,
            Xatol=1e-4,
            Fatol=1e-9,
            MaxFCalls=200,
            MaxIter=200):
    """
    Docstrings for method vqe_solver
    """

    err = ""
    if chemiq == None:
        err = "ERROR: chemiq is needed!!!"
    if init_para is None:
        err = "ERROR: init_para is needed!!!"
    if pauli== None:
        err = "ERROR: pauli is needed!!!" 
    if ansatz == None:
        err = "ERROR: ansatz is needed!!!"
    if err != "":
        raise ValueError(err)

    # init_para 里如果有非法值（比如 [None, None]），pybind11 会抛 TypeError，
    # 这里提前校验成 ValueError，跟其他参数错误保持一致。
    try:
        init_para = [float(x) for x in np.asarray(init_para).ravel().tolist()]
    except (TypeError, ValueError):
        raise ValueError("ERROR: init_para must be all numbers, got %r" % (init_para,))
    
    try:
        from pychemiq.Circuit.Ansatz import ansatz_kind
        _kind = ansatz_kind(ansatz)
    except Exception:
        _kind = None
    if _kind in ("symmetrypreserved", "hardwareefficient") and \
            not any(float(v) != 0.0 for v in init_para):
        import warnings
        warnings.warn(
            "%s 拟设在 init_para 全为 0 时是能量鞍点（梯度恒为 0），优化器不会"
            "移动，返回的只是初值能量。请给非零初值（随机/均匀 π/4/上一轮结果）"
            "或换用 UCC 拟设。" % _kind, RuntimeWarning, stacklevel=2)

    method = method.upper().replace("_","-")
    if method == "NELDER-MEAD":
        method = DEF_NELDER_MEAD 
    elif method == "POWELL":
        method = DEF_POWELL
    elif method == "GRADIENT-DESCENT":
        method = DEF_GRADIENT_DESCENT

    chemiq.set_optimizer_type(method)
    chemiq.set_optimizer_iter_num(MaxIter)
    chemiq.set_optimizer_func_call_num(MaxFCalls)
    chemiq.set_optimizer_xatol(Xatol)
    chemiq.set_optimizer_fatol(Fatol)
    chemiq.set_pauli_group(pauli_group)

    t1 = time()
    result = chemiq.get_optimized_data(0,init_para,pauli,chemiq.qvec,ansatz)
    t2 = time()
    # print the summary information
    print("-------------  Optimization Done! ------------")
    print("Optimization time  : ",t2 - t1," seconds")
    print("Iters              : ",result.iters)
    print("Final quantum state: ",chemiq.get_qstate())
    print("VQE energy         : ",result.fun_val)
    
    return result 
