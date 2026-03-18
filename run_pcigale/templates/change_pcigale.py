import re
from pathlib import Path

def update_pcigale_file(
    ini_path,
    params=None,
    module_map=None,
    output_path=None,
    require_all=True,
):
    """
    Update parameters and/or module names in a pcigale.ini-style file.

    Parameters
    ----------
    ini_path : str or Path
        Path to input pcigale.ini or pcigale.ini.spec
    params : dict, optional
        Mapping of parameter_name -> new_value
        Example: {"additionalerror": 0.1, "cores": 64}
    module_map : dict, optional
        Mapping of old_module -> new_module
        Example: {"m2005": "bc03"}
    output_path : str or Path, optional
        If None, overwrite ini_path
    require_all : bool
        If True, raise an error if any requested edit is not found
    """
    def replace_modules_globally(text, module_map):
        for old, new in module_map.items():
            # Replace whole-word occurrences only
            text = re.sub(
                rf'\b{re.escape(old)}\b',
                new,
                text
            )
        return text
    
    ini_path = Path(ini_path)
    output_path = Path(output_path) if output_path else ini_path

    text = ini_path.read_text()

    found_params = set()
    found_modules = set()

    # --------------------------------------------------
    # 1. Replace key = value parameters
    # --------------------------------------------------
    if params:
        def param_replacer(match):
            key = match.group("key")
            found_params.add(key)
            indent = match.group("indent")
            return f"{indent}{key} = {params[key]}"
            
        param_pattern = re.compile(
            rf'^(?P<indent>\s*)(?P<key>{"|".join(map(re.escape, params.keys()))})\s*=\s*(?P<value>[^\n#]+)',
            flags=re.MULTILINE,
        )

        text = param_pattern.sub(param_replacer, text)

    # --------------------------------------------------
    # 2. Replace module headers [[old]] → [[new]]
    # --------------------------------------------------
    # if module_map:
    #     for old, new in module_map.items():
    #         module_pattern = re.compile(
    #             rf'^(?P<indent>\s*)\[\[\s*{re.escape(old)}\s*\]\]',
    #             flags=re.MULTILINE,
    #         )
    
    #         text, n = module_pattern.subn(
    #             rf'\g<indent>[[{new}]]',
    #             text
    #         )
    
    #         if n > 0:
    #             found_modules.add(old)
    if module_map:
        text = replace_modules_globally(text, module_map)
        found_modules.update(module_map.keys())

    # --------------------------------------------------
    # 3. Sanity checks
    # --------------------------------------------------
    missing = set()

    if params:
        missing |= set(params) - found_params
    if module_map:
        missing |= set(module_map) - found_modules

    if missing and require_all:
        raise RuntimeError(f"Requested edits not found in file: {missing}")

    output_path.write_text(text)

    # --------------------------------------------------
    # 4. Report
    # --------------------------------------------------
    print(f"Updated file: {output_path}")
    for k in found_params:
        print(f"  param:  {k} = {params[k]}")
    for k in found_modules:
        print(f"  module: [[{k}]] → [[{module_map[k]}]]")
