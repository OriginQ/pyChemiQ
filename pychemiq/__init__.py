__version__ = "1.2.0"

import ctypes
import ctypes.util
import platform


def _preload_protobuf():
    """

    """
    if "Windows" in platform.platform():
        return
    import os
    if os.environ.get("PYCHEMIQ_NO_PROTOBUF_PRELOAD"):
        return  # 调试用：跳过预载
    candidates = [ctypes.util.find_library("protobuf"), "libprotobuf.so.31",
                  "libprotobuf.so"]
    for name in candidates:
        if not name:
            continue
        try:
            ctypes.CDLL(name, mode=ctypes.RTLD_GLOBAL)
            return
        except OSError:
            continue


_preload_protobuf()

from .pychemiq import *
from .Transform.Mapping import *
from .Optimizer import *

from .Circuit.Ansatz import *
from .Circuit.Ansatz import UCC as ucc
from .Circuit.Ansatz import UserDefine as user_define
from .Circuit.Ansatz import SymmetryPreserved as symmetry_preserved
from .Circuit.Ansatz import HardwareEfficient as hardware_efficient

from .Molecules import *
from .Utils import * 
from .RealChip import *
