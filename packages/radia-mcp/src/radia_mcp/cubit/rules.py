"""
Lint rules for Cubit mesh export Python scripts.

Each rule function receives (filepath, lines) and returns a list of findings.
A finding is a dict with keys: line, severity, rule, message.
"""

import ast
import re
import os
from typing import List, Dict

# The .vol conversion calls the rules key on: radia.cubit_to_netgen.Build(...),
# vol_mesh.mesh_from_cubit(...) and the cubit_export_vol tool.
_VOL_EXPORT = re.compile(r'\b(?:cubit_to_netgen\.Build(?:WithMetadata)?|mesh_from_cubit|cubit_export_vol)\s*\(')
# The APREPRO command of the removed native plugin.
_RETIRED_EXPORT_VOL = re.compile(r"""cubit\.cmd\s*\(\s*f?["'].*\bexport\s+vol\s""", re.IGNORECASE)


def check_retired_export_vol(filepath: str, lines: List[str]) -> List[Dict]:
	"""CRITICAL: ``cubit.cmd('export vol ...')`` needs the removed native plugin."""
	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if not stripped.startswith('#') and _RETIRED_EXPORT_VOL.search(stripped):
			return [{
				'line': i,
				'severity': 'CRITICAL',
				'rule': 'retired-export-vol-command',
				'message': (
					'The `export vol` command came from the removed native plugin. '
					"In the export worker's Python: from radia import cubit_to_netgen; "
					'cubit_to_netgen.Build(order=N).Save("f.vol"), or call the MCP tool '
					'cubit_export_vol(journal, "f.vol", order=N).'
				),
			}]
	return []


def _required_before_export(name: str, doc: str, required: re.Pattern, rule: str, message: str):
	"""A rule that reports the first export line when no line matches ``required``."""

	def check(filepath: str, lines: List[str]) -> List[Dict]:
		export_line = None
		found = False
		for i, line in enumerate(lines, 1):
			stripped = line.strip()
			if stripped.startswith('#'):
				continue
			if export_line is None and _VOL_EXPORT.search(stripped):
				export_line = i
			if required.search(stripped):
				found = True
		if export_line is None or found:
			return []
		return [{'line': export_line, 'severity': 'CRITICAL', 'rule': rule, 'message': message}]

	check.__name__ = check.__qualname__ = name
	check.__doc__ = doc
	return check


check_missing_block_registration = _required_before_export(
	"check_missing_block_registration", "CRITICAL: Export called without any block registration.",
	re.compile(r'cubit\.cmd\s*\(\s*["\'].*\bblock\b', re.IGNORECASE), 'missing-block-registration',
	'Export function called but no block registration found. '
	'Add: cubit.cmd("block 1 add tet all") before export.')


def check_geometry_block_for_2nd_order(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Geometry block used with element type conversion."""
	findings = []

	# Find blocks that add geometry (volume/surface)
	geom_block_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+(?:add\s+)?(?:volume|surface)\b',
		re.IGNORECASE
	)
	# Find blocks that set element type
	elem_type_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+element\s+type\b',
		re.IGNORECASE
	)

	geom_blocks = {}  # block_id -> line_number
	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		match = geom_block_pattern.search(stripped)
		if match:
			geom_blocks[match.group(1)] = i

	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		match = elem_type_pattern.search(stripped)
		if match and match.group(1) in geom_blocks:
			findings.append({
				'line': i,
				'severity': 'HIGH',
				'rule': 'geometry-block-2nd-order',
				'message': (
					f'Block {match.group(1)} contains geometry (volume/surface), '
					f'not mesh elements. Element type conversion has no effect on '
					f'geometry blocks. Use "block {match.group(1)} add tet all" instead.'
				),
			})
	return findings


def check_missing_cubit_init(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Script imports cubit but does not call cubit.init()."""
	findings = []
	has_cubit_import = any(
		re.search(r'^\s*import\s+cubit\b', line) or
		re.search(r'^\s*from\s+cubit\b', line)
		for line in lines
	)
	if not has_cubit_import:
		return findings

	has_init = any('cubit.init' in line for line in lines)
	if not has_init:
		findings.append({
			'line': 1,
			'severity': 'HIGH',
			'rule': 'missing-cubit-init',
			'message': (
				'Script imports cubit but does not call cubit.init(). '
				"Add: cubit.init(['cubit', '-nojournal', '-batch'])"
			),
		})
	return findings


def check_wrong_connectivity_for_2nd_order(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: get_connectivity used when 2nd order elements are present."""
	findings = []
	has_2nd_order = any(
		re.search(r'element\s+type\s+(?:tetra10|hex20|hex27|wedge15|tri6|quad[89])', line, re.IGNORECASE)
		for line in lines
	)
	if not has_2nd_order:
		return findings

	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		if 'get_connectivity(' in stripped and 'get_expanded_connectivity(' not in stripped:
			findings.append({
				'line': i,
				'severity': 'HIGH',
				'rule': 'wrong-connectivity-2nd-order',
				'message': (
					'get_connectivity() returns only corner nodes (1st order). '
					'For 2nd order elements, use get_expanded_connectivity() instead.'
				),
			})
	return findings


def check_element_type_before_add(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Element type set before elements added to block."""
	findings = []
	elem_type_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+element\s+type\b',
		re.IGNORECASE
	)
	block_add_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+add\b',
		re.IGNORECASE
	)

	elem_type_lines = {}  # block_id -> first line with element type
	block_add_lines = {}  # block_id -> first line with add

	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue

		match = elem_type_pattern.search(stripped)
		if match:
			bid = match.group(1)
			if bid not in elem_type_lines:
				elem_type_lines[bid] = i

		match = block_add_pattern.search(stripped)
		if match:
			bid = match.group(1)
			if bid not in block_add_lines:
				block_add_lines[bid] = i

	for bid, type_line in elem_type_lines.items():
		if bid in block_add_lines and type_line < block_add_lines[bid]:
			findings.append({
				'line': type_line,
				'severity': 'HIGH',
				'rule': 'element-type-before-add',
				'message': (
					f'Block {bid} element type set at line {type_line} before '
					f'elements added at line {block_add_lines[bid]}. '
					f'Element type must be set AFTER adding elements to the block.'
				),
			})
	return findings


def check_hardcoded_absolute_paths(filepath: str, lines: List[str]) -> List[Dict]:
	"""MODERATE: Hardcoded absolute paths in sys.path or path assignments."""
	findings = []
	patterns = [
		re.compile(r'sys\.path\.(?:insert|append)\s*\(\s*(?:\d+\s*,\s*)?r?["\'][A-Za-z]:\\'),
		re.compile(r'sys\.path\.(?:insert|append)\s*\(\s*(?:\d+\s*,\s*)?r?["\'][A-Za-z]:/'),
	]
	# Allow known Cubit and NGSolve paths (common in examples)
	allow_patterns = [
		re.compile(r'Coreform Cubit', re.IGNORECASE),
		re.compile(r'NGSolve', re.IGNORECASE),
		re.compile(r'os\.environ\.get\s*\(\s*["\']CUBIT_PATH["\']'),  # CUBIT_PATH env var pattern
	]

	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		for pattern in patterns:
			if pattern.search(stripped):
				# Skip allowed paths
				if any(ap.search(stripped) for ap in allow_patterns):
					continue
				findings.append({
					'line': i,
					'severity': 'MODERATE',
					'rule': 'hardcoded-absolute-path',
					'message': (
						'Hardcoded absolute path detected. '
						'Use os.environ.get("CUBIT_PATH", "...") for Cubit paths '
						'or os.path.dirname(__file__) for relative paths.'
					),
				})
				break
	return findings


def check_missing_boundary_block(filepath: str, lines: List[str]) -> List[Dict]:
	"""MODERATE: Volume element blocks but no surface element blocks."""
	findings = []
	has_3d_block = any(
		re.search(r'block\s+\d+\s+add\s+(?:tet|hex|wedge|pyramid)\b', line, re.IGNORECASE)
		for line in lines
	)
	has_2d_block = any(
		re.search(r'block\s+\d+\s+add\s+(?:tri|quad|face)\b', line, re.IGNORECASE)
		for line in lines
	)
	# Also check geometry-based surface blocks
	has_surface_block = any(
		re.search(r'block\s+\d+\s+(?:add\s+)?surface\b', line, re.IGNORECASE)
		for line in lines
	)
	# Only flag for Netgen/curved exports (boundary elements most important)
	has_vol_export = any(_VOL_EXPORT.search(line) for line in lines)

	if has_3d_block and not has_2d_block and not has_surface_block and has_vol_export:
		findings.append({
			'line': 1,
			'severity': 'MODERATE',
			'rule': 'missing-boundary-block',
			'message': (
				'Volume element block found but no surface element block. '
				'For Netgen export with boundary conditions, add: '
				'cubit.cmd("block 2 add tri all")'
			),
		})
	return findings


def check_ambiguous_face_block(filepath: str, lines: List[str]) -> List[Dict]:
	"""LOW: `block add face` is ambiguous between APREPRO and Python API use.

	In Cubit commands, `face` is a generic surface-element selector that can
	collect triangles and/or quads. Python block inspection APIs are
	element-specific (`get_block_tris`, `get_block_quads`), so export scripts
	should normally use `tri` for tet surface meshes and `quad` for hex
	surface meshes. Use `face` only when the block is intentionally mixed and
	the line says so.
	"""
	findings = []
	face_block_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+\d+\s+add\s+face\b',
		re.IGNORECASE,
	)
	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		if not face_block_pattern.search(stripped):
			continue
		low = stripped.lower()
		if 'mixed' in low and 'tri' in low and 'quad' in low:
			continue
		findings.append({
			'line': i,
			'severity': 'LOW',
			'rule': 'ambiguous-face-block',
			'message': (
				'`block add face` is ambiguous: APREPRO `face` means '
				'generic surface elements, while Python APIs split them into '
				'tri/quads (`get_block_tris`, `get_block_quads`). Use '
				'`block N add tri all ...` for tet boundaries or '
				'`block N add quad all ...` for hex boundaries. If this is '
				'intentionally a mixed tri/quad boundary, add a comment on '
				'the same line containing "mixed tri/quad".'
			),
		})
	return findings


check_missing_mesh_command = _required_before_export(
	"check_missing_mesh_command", "CRITICAL: Export called but no mesh command found.",
	re.compile(r'cubit\.cmd\s*\(\s*["\'].*\b(?:mesh\s+(?:volume|surface|curve)|tetmesh|trimesh)\b', re.IGNORECASE),
	'missing-mesh-command',
	'Export function called but no mesh command found. '
	'Add: cubit.cmd("mesh volume all") before export.')


class _LiveMeshCurveVisitor(ast.NodeVisitor):
	def __init__(self):
		self.live = set()
		self.line = None

	def _is_live(self, value):
		if isinstance(value, ast.Name):
			return value.id in self.live
		if isinstance(value, ast.NamedExpr):
			return self._is_live(value.value)
		if not isinstance(value, ast.Call):
			return False
		func = value.func
		name = func.id if isinstance(func, ast.Name) else getattr(func, 'attr', None)
		if name == 'mesh_from_cubit':
			return True
		return (name == 'Mesh' and len(value.args) == 1 and not value.keywords
		        and self._is_live(value.args[0]))

	def visit_Call(self, node):
		func = node.func
		if isinstance(func, ast.Attribute) and func.attr == 'Curve' and self._is_live(func.value):
			if self.line is None or func.lineno < self.line:
				self.line = func.lineno
		self.generic_visit(node)

	def _bind(self, target, is_live):
		if isinstance(target, ast.Name):
			if is_live:
				self.live.add(target.id)
			else:
				self.live.discard(target.id)
		elif isinstance(target, (ast.Tuple, ast.List)):
			for item in target.elts:
				self._bind(item, False)
		elif isinstance(target, ast.Starred):
			self._bind(target.value, False)

	def visit_Assign(self, node):
		self.generic_visit(node)
		is_live = self._is_live(node.value)
		for target in node.targets:
			self._bind(target, is_live)

	def visit_AnnAssign(self, node):
		self.generic_visit(node)
		if node.value is not None:
			self._bind(node.target, self._is_live(node.value))

	def visit_AugAssign(self, node):
		self.generic_visit(node)
		self._bind(node.target, False)

	def visit_Delete(self, node):
		self.generic_visit(node)
		for target in node.targets:
			self._bind(target, False)

	def visit_NamedExpr(self, node):
		self.generic_visit(node)
		self._bind(node.target, self._is_live(node.value))

	def visit_For(self, node):
		self.visit(node.iter)
		zero_iterations = self.live.copy()
		self._bind(node.target, False)
		for statement in node.body:
			self.visit(statement)
		self.live.update(zero_iterations)
		for statement in node.orelse:
			self.visit(statement)

	visit_AsyncFor = visit_For

	def visit_With(self, node):
		for item in node.items:
			self.visit(item.context_expr)
			if item.optional_vars is not None:
				self._bind(item.optional_vars, False)
		for statement in node.body:
			self.visit(statement)

	visit_AsyncWith = visit_With

	def visit_Try(self, node):
		before_try = self.live.copy()
		for statement in node.body:
			self.visit(statement)
		handler_entry = before_try | self.live
		for statement in node.orelse:
			self.visit(statement)
		after_try = self.live.copy()
		for handler in node.handlers:
			self.live = handler_entry.copy()
			self.visit(handler)
			after_try.update(self.live)
		self.live = after_try
		for statement in node.finalbody:
			self.visit(statement)

	visit_TryStar = visit_Try

	def visit_ExceptHandler(self, node):
		if node.type is not None:
			self.visit(node.type)
		if node.name:
			self.live.discard(node.name)
		for statement in node.body:
			self.visit(statement)
		if node.name:
			self.live.discard(node.name)

	def visit_comprehension(self, node):
		self.visit(node.iter)
		self._bind(node.target, False)
		for condition in node.ifs:
			self.visit(condition)

	def _visit_comprehension_expr(self, node, *results):
		# Comprehension targets are local and bound before the result runs.
		outer_live, self.live = self.live, set(self.live)
		for generator in node.generators:
			self.visit(generator)
		for result in results:
			self.visit(result)
		# Only assignment expressions can add live names here. Eager comprehensions
		# bind them in the enclosing scope, but might have zero iterations.
		if not isinstance(node, ast.GeneratorExp):
			outer_live.update(self.live)
		self.live = outer_live

	def visit_ListComp(self, node):
		self._visit_comprehension_expr(node, node.elt)

	visit_SetComp = visit_GeneratorExp = visit_ListComp

	def visit_DictComp(self, node):
		self._visit_comprehension_expr(node, node.key, node.value)

	def _visit_scope(self, statements):
		# Infer local bindings only; callers and enclosing scopes can rebind names.
		outer_live, self.live = self.live, set()
		for statement in statements:
			self.visit(statement)
		self.live = outer_live

	def visit_FunctionDef(self, node):
		self._visit_scope(node.body)
		self.live.discard(node.name)

	visit_AsyncFunctionDef = visit_FunctionDef
	visit_ClassDef = visit_FunctionDef

	def visit_Lambda(self, node):
		self._visit_scope([node.body])


def check_manual_curve(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH/MODERATE: NGSolve ``mesh.Curve(p)`` where the Cubit route curves the mesh.

	A mesh from ``vol_mesh.mesh_from_cubit`` is curved again with
	``vol_mesh.curve(mesh, p)``; ``mesh.Curve(p)`` skips the model check, the
	geometric refit and the periodic copy (HIGH).  Otherwise ``.Curve(p >= 2)``
	without a Cubit conversion call or an OCC ``GenerateMesh`` is the legacy pattern (MODERATE).
	"""
	code = [(i, line.strip()) for i, line in enumerate(lines, 1)
	        if not line.strip().startswith('#')]
	def first(pattern):
		return next((i for i, text in code if re.search(pattern, text)), None)
	if any('mesh_from_cubit' in text for _, text in code):
		try:
			tree = ast.parse('\n'.join(lines), filename=filepath)
		except SyntaxError:
			return []
		visitor = _LiveMeshCurveVisitor()
		visitor.visit(tree)
		line = visitor.line
		if line is not None:
			return [{
				'line': line,
				'severity': 'HIGH',
				'rule': 'curve-on-live-cubit-mesh',
				'message': (
					'mesh.Curve() called on a mesh from vol_mesh.mesh_from_cubit. '
					'Use vol_mesh.curve(mesh, p): it checks that the Cubit model is unchanged '
					'and applies the geometric refit and the periodic copy. '
					'See: knowledge topic "export", In-memory mesh'
				),
			}]
		return []
	line = first(r'\.Curve\s*\(\s*[2-9]')
	if line is None:
		return []
	if any(_VOL_EXPORT.search(text) or 'GenerateMesh' in text for _, text in code):
		return []
	return [{
		'line': line,
		'severity': 'MODERATE',
		'rule': 'curve-without-export-vol',
		'message': (
			'mesh.Curve() called but no Cubit conversion found. '
			'For Cubit meshes, convert at the order needed with '
			'cubit_to_netgen.Build(order=N).Save("f.vol") or cubit_export_vol, or, in the Cubit session, '
			'build the mesh with vol_mesh.mesh_from_cubit and change its order with '
			'vol_mesh.curve(mesh, p). See: netgen_workflow_guide("cubit_export_vol")'
		),
	}]


# Conversion calls that take the refit choice, with the position of ``order``.
_REFIT_CALLS = {'Build': 0, 'BuildWithMetadata': 0, 'mesh_from_cubit': 0, 'Save': 2,
                'curve': 1, 'Curve': 1, 'cubit_export_vol': 2, 'run_export': 2}
_REFIT_OWNERS = ('cubit_to_netgen', 'vol_mesh', 'native', 'runner', '_runner')


def _refit_call_order(node):
	"""``(order node or None)`` for a conversion call that takes ``refit``, else ``False``."""
	func = node.func
	if isinstance(func, ast.Attribute):
		name, owner = func.attr, func.value
		owner_name = owner.id if isinstance(owner, ast.Name) else getattr(owner, 'attr', '')
		if name not in _REFIT_CALLS or owner_name not in _REFIT_OWNERS:
			return False
	elif isinstance(func, ast.Name) and func.id in ('cubit_export_vol', 'mesh_from_cubit', 'run_export'):
		name = func.id
	else:
		return False
	for keyword in node.keywords:
		if keyword.arg == 'order':
			return keyword.value
	position = _REFIT_CALLS[name]
	return node.args[position] if len(node.args) > position else None


def check_refit_choice(filepath: str, lines: List[str]) -> List[Dict]:
	"""CRITICAL/MODERATE: a Cubit conversion at order >= 3 without the ``refit`` choice.

	Order >= 3 needs ``refit=True`` or ``refit=False`` (no default) and raises
	without it; ``refit=True`` at order <= 2 raises too.  A literal order is
	checked exactly (CRITICAL); a computed order without ``refit`` is
	reported as MODERATE, since it fails only when the order is >= 3.
	"""
	try:
		tree = ast.parse('\n'.join(lines), filename=filepath)
	except SyntaxError:
		return []
	findings = []
	guide = 'See: cubit_lookup("Choosing refit").'
	for node in ast.walk(tree):
		if not isinstance(node, ast.Call):
			continue
		order = _refit_call_order(node)
		if order is False:
			continue
		refit = next((k.value for k in node.keywords if k.arg == 'refit'), None)
		literal = order.value if isinstance(order, ast.Constant) and type(order.value) is int else None
		if literal is not None and literal <= 2:
			if isinstance(refit, ast.Constant) and refit.value is True:
				findings.append({'line': node.lineno, 'severity': 'CRITICAL', 'rule': 'refit-at-low-order',
				                 'message': f'refit=True at order {literal} raises: the refit applies only '
				                            f'to order >= 3. Drop it. {guide}'})
			continue
		if refit is not None or order is None:
			continue
		if literal is not None:
			findings.append({'line': node.lineno, 'severity': 'CRITICAL', 'rule': 'refit-not-chosen',
			                 'message': f'order {literal} needs refit=True or refit=False (no default; it '
			                            'raises without). Cubit meshes: refit=True usually helps; when unsure, '
			                            f'curve both ways and keep the better. {guide}'})
		else:
			findings.append({'line': node.lineno, 'severity': 'MODERATE', 'rule': 'refit-not-chosen',
			                 'message': 'no refit choice: this raises when the order is >= 3. Pass '
			                            f'refit=True or refit=False for those orders. {guide}'})
	return findings


def check_missing_block_names(filepath: str, lines: List[str]) -> List[Dict]:
	"""LOW: Blocks registered without names (best practice)."""
	findings = []
	# Only check files that have export calls
	export_pattern = _VOL_EXPORT
	has_export = any(
		export_pattern.search(line) for line in lines
		if not line.strip().startswith('#')
	)
	if not has_export:
		return findings

	block_add_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+add\b', re.IGNORECASE
	)
	block_name_pattern = re.compile(
		r'cubit\.cmd\s*\(\s*["\']block\s+(\d+)\s+name\b', re.IGNORECASE
	)

	added_blocks = set()
	named_blocks = set()

	for line in lines:
		stripped = line.strip()
		if stripped.startswith('#'):
			continue
		match = block_add_pattern.search(stripped)
		if match:
			added_blocks.add(match.group(1))
		match = block_name_pattern.search(stripped)
		if match:
			named_blocks.add(match.group(1))

	unnamed = added_blocks - named_blocks
	if unnamed:
		unnamed_sorted = sorted(unnamed, key=int)
		findings.append({
			'line': 1,
			'severity': 'LOW',
			'rule': 'missing-block-names',
			'message': (
				f'Block(s) {", ".join(unnamed_sorted)} registered without names. '
				f'Best practice: cubit.cmd(\'block {unnamed_sorted[0]} name "domain"\')'
			),
		})
	return findings


def check_non_ascii_bytes(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Non-ASCII bytes in Python file loaded by Cubit (cp932 crash).

	Cubit's embedded Python uses cp932 on Japanese Windows.
	Any non-ASCII byte (em dash, smart quotes, etc.) causes
	UnicodeDecodeError when Cubit plays or reads the script.
	"""
	findings = []
	try:
		with open(filepath, 'rb') as f:
			raw = f.read()
	except (OSError, IOError):
		return findings

	for i, b in enumerate(raw):
		if b > 127:
			# Find line number
			line_num = raw[:i].count(b'\n') + 1
			context = raw[max(0, i - 10):i + 10]
			findings.append({
				'line': line_num,
				'severity': 'HIGH',
				'rule': 'non-ascii-byte',
				'message': (
					f'Non-ASCII byte 0x{b:02x} found. '
					f'Cubit cp932 will crash. Use ASCII only. '
					f'Context: {context!r}'
				),
			})
			break  # One finding is enough
	return findings


def check_qt_imports(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Qt class used but not imported (NameError at runtime).

	Checks that all Qt classes referenced in the code are present
	in PySide6 import statements.
	"""
	findings = []
	qt_classes_used = set()
	qt_classes_imported = set()

	# Common Qt classes used in Cubit panels
	known_qt = {
		'QAction', 'QApplication', 'QMainWindow', 'QMenu', 'QMenuBar',
		'QMessageBox', 'QToolBar', 'QWidget', 'QDialog', 'QFileDialog',
		'QLabel', 'QPushButton', 'QVBoxLayout', 'QHBoxLayout',
		'QFormLayout', 'QLineEdit', 'QComboBox', 'QSpinBox',
		'QTableWidget', 'QDialogButtonBox', 'QProcess', 'QTimer',
	}

	import_pattern = re.compile(r'from\s+PySide6\.\w+\s+import\s+(.+)')

	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith('#'):
			continue

		# Collect imports
		m = import_pattern.match(stripped)
		if m:
			names = m.group(1)
			# Handle multi-line imports (parenthesized)
			names = names.replace('(', '').replace(')', '').replace('\\', '')
			for name in names.split(','):
				name = name.strip()
				if name:
					qt_classes_imported.add(name)

		# Collect usage
		for cls in known_qt:
			if cls in stripped and cls not in qt_classes_imported:
				# Check it's actually used as a class (not in a string/comment)
				if re.search(rf'\b{cls}\s*\(', stripped):
					qt_classes_used.add((cls, i))

	for cls, line_num in sorted(qt_classes_used):
		if cls not in qt_classes_imported:
			findings.append({
				'line': line_num,
				'severity': 'HIGH',
				'rule': 'missing-qt-import',
				'message': f'{cls} used but not imported from PySide6.',
			})
	return findings


def check_no_pyqt5_imports(filepath: str, lines: List[str]) -> List[Dict]:
	"""HIGH: Cubit Mesh Export UI is PySide6-only on Coreform Cubit 2026.8 or newer."""
	findings = []
	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith("#"):
			continue
		if re.search(r"\b(?:from\s+PyQt5|import\s+PyQt5)\b", stripped):
			findings.append({
				"line": i,
				"severity": "HIGH",
				"rule": "pyqt5-import-forbidden",
				"message": (
					"PyQt5 is not supported. Cubit scripts target Coreform "
					"Cubit 2026.8 or newer and must use PySide6 only."
				),
			})
	return findings


def _looks_like_cubit_toolbar_script(filepath: str, lines: List[str]) -> bool:
	"""Heuristic: is this a Cubit in-process toolbar script?

	Triggers on any of:
	  - First line is `#!python` (Cubit toolbar shebang convention).
	  - Anywhere contains `__name__ == '_coreform_cubit'`.
	  - File path includes a `scripts/` segment and imports PySide6
	    (but does NOT call `cubit.init(` - that would be an external
	    launcher / panel).
	"""
	if not lines:
		return False
	first = lines[0].strip() if lines else ""
	if first.startswith("#!python"):
		return True
	joined = "".join(lines)
	if "_coreform_cubit" in joined:
		return True
	# Heuristic path + import check
	path_ok = (
		os.sep + "scripts" + os.sep in filepath.replace("/", os.sep)
		or "toolbar" in os.path.basename(filepath).lower()
	)
	if path_ok:
		imports_qt = bool(re.search(r"from\s+PySide6\.", joined))
		calls_init = "cubit.init(" in joined
		if imports_qt and not calls_init:
			return True
	return False


def check_cubit_toolbar_import_parens(filepath: str,
                                       lines: List[str]) -> List[Dict]:
	"""HIGH: Cubit in-process Python importer fails on parenthesized
	multi-line imports. Use backslash continuations instead.

	Only fires on scripts that look like Cubit in-process toolbar
	scripts (detected via _looks_like_cubit_toolbar_script).
	"""
	findings: List[Dict] = []
	if not _looks_like_cubit_toolbar_script(filepath, lines):
		return findings

	# Look for `from X import (` possibly on the same line, or `from X
	# import \n(` pattern across two lines.
	i = 0
	while i < len(lines):
		line = lines[i].rstrip("\n")
		stripped = line.strip()
		if stripped.startswith("#"):
			i += 1
			continue
		m = re.match(r"from\s+PySide6\.\w+\s+import\s*(\(.*)?$",
		             stripped)
		if m:
			has_paren_here = m.group(2) is not None and "(" in m.group(2)
			# Either parens on this line or on the next non-blank line
			next_line = ""
			if i + 1 < len(lines):
				next_line = lines[i + 1].strip()
			if has_paren_here or next_line.startswith("("):
				findings.append({
					"line": i + 1,
					"severity": "HIGH",
					"rule": "cubit-toolbar-import-parens",
					"message": (
						"Parenthesized multi-line import will fail in "
						"Cubit's in-process Python importer. Use "
						"backslash continuations: "
						"`from PySide6.QtWidgets import QDialog, "
						"QLabel, \\\\\\n    QLineEdit`"
					),
				})
		i += 1
	return findings


def check_cubit_toolbar_missing_shebang(filepath: str,
                                         lines: List[str]) -> List[Dict]:
	"""MODERATE: Cubit toolbar Python scripts should start with
	`#!python` so Cubit's loader parses them as Python (not as journal
	command language).

	Fires only when a file is under a `scripts/` directory AND references
	PySide6 (so it's clearly a Cubit toolbar script) but is missing
	the shebang.
	"""
	findings: List[Dict] = []
	if not lines:
		return findings
	# Use stricter detection: path must include `scripts/` or `toolbar`
	# AND the file must import Qt (avoid false positives on normal
	# external Python scripts).
	path_norm = filepath.replace("/", os.sep).lower()
	is_in_toolbar_dir = (
		(os.sep + "scripts" + os.sep) in path_norm
		or "toolbar" in os.path.basename(path_norm)
	)
	if not is_in_toolbar_dir:
		return findings
	joined = "".join(lines)
	if not re.search(r"from\s+PySide6\.", joined):
		return findings
	first = lines[0].strip()
	if first.startswith("#!python"):
		return findings
	# shebang may be valid but not python-specific (e.g. `#!/usr/bin/env python`)
	if first.startswith("#!") and "python" in first:
		return findings  # acceptable though not canonical
	findings.append({
		"line": 1,
		"severity": "MODERATE",
		"rule": "cubit-toolbar-missing-shebang",
		"message": (
			"Cubit toolbar Python scripts should start with "
			"`#!python` so the toolbar loader parses them as Python "
			"(not Cubit journal commands). Current first line: "
			f"{first[:60]!r}"
		),
	})
	return findings


def check_cubit_toolbar_missing_claro_parent(filepath: str,
                                              lines: List[str]) -> List[Dict]:
	"""LOW: QDialog constructed inside a Cubit toolbar script without a
	parent argument - the dialog can fall behind Cubit's main window.

	Fix by calling `find_claro()` and passing the result as `parent=`.
	See `cubit_docs`.
	"""
	findings: List[Dict] = []
	if not _looks_like_cubit_toolbar_script(filepath, lines):
		return findings

	joined = "".join(lines)
	# If find_claro is defined/imported AND passed, assume OK. Only fire
	# on QDialog()/.__init__() calls that are clearly parent-less.
	for i, line in enumerate(lines, 1):
		stripped = line.strip()
		if stripped.startswith("#"):
			continue
		# class FooDialog(QDialog): ... super().__init__()  <- no parent arg
		m = re.match(r"\s*super\(\s*\)\.__init__\s*\(\s*\)\s*$", stripped)
		if m:
			# Heuristic: the containing class should be a QDialog
			# subclass. Look backward for `class X(QDialog)`.
			window = lines[max(0, i - 30): i]
			if any(re.search(r"class\s+\w+\s*\(\s*QDialog", w)
			       for w in window):
				findings.append({
					"line": i,
					"severity": "LOW",
					"rule": "cubit-toolbar-missing-claro-parent",
					"message": (
						"QDialog subclass calls super().__init__() with "
						"no parent. In Cubit toolbar scripts, pass the "
						"Cubit main window as parent (find_claro() + "
						"parent=claro) so the dialog does not fall "
						"behind the Cubit window."
					),
				})
	return findings


# All rules in execution order
ALL_RULES = [
	check_retired_export_vol,
	check_missing_block_registration,
	check_missing_mesh_command,
	check_geometry_block_for_2nd_order,
	check_missing_cubit_init,
	check_wrong_connectivity_for_2nd_order,
	check_element_type_before_add,
	check_hardcoded_absolute_paths,
	check_missing_boundary_block,
	check_ambiguous_face_block,
	check_manual_curve,
	check_refit_choice,
	check_missing_block_names,
	check_non_ascii_bytes,
	check_no_pyqt5_imports,
	check_qt_imports,
	check_cubit_toolbar_import_parens,
	check_cubit_toolbar_missing_shebang,
	check_cubit_toolbar_missing_claro_parent,
]
