import os
from typing import TYPE_CHECKING, Any, ClassVar, Dict

from qcelemental.models.v2 import AtomicResult, Provenance
from qcelemental.util import safe_version, which_import

from qcengine.exceptions import InputError, ResourceError
from qcengine.programs.model import ProgramHarness

if TYPE_CHECKING:
    from qcelemental.models.v2 import AtomicInput

    from qcengine.config import TaskConfig


class FAIRChemHarness(ProgramHarness):
    """A harness to run Meta's UMA and other fairchem models <https://github.com/facebookresearch/fairchem>

    ``model.method`` is a name from ``fairchem.core.pretrained_mlip.available_models`` (``uma-s-1p2p1``,
    ``uma-m-1p1``, ...) or the path to a ``.pt`` file. Named checkpoints download to fairchem's cache
    (``~/.cache/fairchem`` or ``FAIRCHEM_CACHE_DIR``) on first use. UMA weights are gated: accept the license at
    https://huggingface.co/facebook/UMA and run ``hf auth login`` first.

    Keywords:
        task_name (str): model head, default ``omol``. The periodic heads (``omat``, ``oc20``, ``odac``, ``omc``)
            need a unit cell, which QCSchema Molecule does not carry, so only ``omol`` is accepted.
        device (str): ``auto`` (default), ``cpu`` or ``cuda``.
        inference_settings (str): a fairchem preset, default ``default`` (UMA Nitro on a capable GPU, else
            ``multigpu``). ``default``, ``nitro`` and ``multigpu`` use TF32 on CUDA; ``high-precision`` is full
            FP32; ``batch`` keeps the experts unmerged for varied systems.
    """

    _CACHE = {}

    _defaults: ClassVar[Dict[str, Any]] = {
        "name": "FAIRChem",
        "scratch": False,
        "thread_safe": True,
        "thread_parallel": False,
        "node_parallel": False,
        "managed_memory": False,
    }

    version_cache: Dict[str, str] = {}

    @staticmethod
    def found(raise_error: bool = False) -> bool:
        return which_import(
            "fairchem.core",
            return_bool=True,
            raise_error=raise_error,
            raise_msg="Please install via `pip install fairchem-core`.",
        )

    def get_version(self) -> str:
        self.found(raise_error=True)

        which_prog = which_import("fairchem.core")
        if which_prog not in self.version_cache:
            import fairchem.core

            self.version_cache[which_prog] = safe_version(fairchem.core.__version__)

        return self.version_cache[which_prog]

    @staticmethod
    def resolve_device(keywords: Dict[str, Any]) -> str:
        """Honor an explicit ``device`` keyword, else cuda if available. fairchem accepts only cpu and cuda."""
        import torch

        requested = keywords.get("device", "auto")
        if requested != "auto":
            return requested
        return "cuda" if torch.cuda.is_available() else "cpu"

    def load_model(self, name: str, device: str, inference_settings: str):
        key = (name, device, inference_settings)
        if key in self._CACHE:
            return self._CACHE[key]

        from fairchem.core import pretrained_mlip
        from fairchem.core.units.mlip_unit import load_predict_unit

        try:
            if os.path.isfile(name):
                self._CACHE[key] = load_predict_unit(name, inference_settings, device=device)
            elif name in pretrained_mlip.available_models:
                self._CACHE[key] = pretrained_mlip.get_predict_unit(
                    name, inference_settings=inference_settings, device=device
                )
            else:
                raise InputError(
                    f"FAIRChem model {name} not recognized. Available: {sorted(pretrained_mlip.available_models)}"
                )
        except (ValueError, AssertionError) as e:  # inference_settings is not a fairchem preset
            raise InputError(str(e)) from e
        except OSError as e:  # Hugging Face errors (gated repo, offline) all derive from OSError
            raise ResourceError(
                f"Could not load {name} ({type(e).__name__}: {e}). Weights download from Hugging Face on first use; "
                "UMA is gated, so accept the license at https://huggingface.co/facebook/UMA and run `hf auth login`."
            ) from e
        return self._CACHE[key]

    def compute(self, input_data: "AtomicInput", config: "TaskConfig"):
        self.found(raise_error=True)

        from qcengine.units import ureg

        spec = input_data.specification
        if spec.driver not in ["energy", "gradient"]:
            raise InputError(
                f"FAIRChem can only compute energy and gradient driver methods. Requested {spec.driver} not supported."
            )

        name = spec.model.method
        device = self.resolve_device(spec.keywords)
        inference_settings = spec.keywords.get("inference_settings", "default")
        task_name = spec.keywords.get("task_name", "omol")
        predictor = self.load_model(name, device, inference_settings)

        from ase import Atoms
        from fairchem.core import FAIRChemCalculator

        try:
            calc = FAIRChemCalculator(predictor, task_name=task_name)
        except ValueError as e:  # task_name is not a head of this model
            raise InputError(str(e)) from e
        if calc.task_name != "omol":
            raise InputError(f"FAIRChem head {task_name} needs a unit cell, which QCSchema Molecule lacks; use omol.")

        # the omol head reads integer charge and spin multiplicity from atoms.info
        atoms = Atoms(
            numbers=input_data.molecule.atomic_numbers,
            positions=input_data.molecule.geometry * ureg.conversion_factor("bohr", "angstrom"),
            info={
                "charge": int(input_data.molecule.molecular_charge),
                "spin": int(input_data.molecule.molecular_multiplicity),
            },
        )
        atoms.calc = calc
        energy = atoms.get_potential_energy()
        forces = atoms.get_forces()

        ret_data = {
            "input_data": input_data,
            "molecule": input_data.molecule,
            "success": False,
            "properties": {
                "return_energy": energy * ureg.conversion_factor("eV", "hartree"),
                "return_gradient": -1.0 * forces * ureg.conversion_factor("eV / angstrom", "hartree / bohr"),
                "calcinfo_natom": len(input_data.molecule.atomic_numbers),
            },
            "extras": {
                "fairchem": {
                    "model": name,
                    "task_name": task_name,
                    "device": device,
                    "inference_settings": inference_settings,
                }
            },
        }
        if spec.driver == "energy":
            ret_data["return_result"] = ret_data["properties"]["return_energy"]
        else:
            ret_data["return_result"] = ret_data["properties"]["return_gradient"]

        ret_data["provenance"] = Provenance(
            creator="fairchem", version=self.get_version(), routine="FAIRChemCalculator"
        )

        ret_data["success"] = True

        return AtomicResult(**ret_data)
