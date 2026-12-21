''' 
Module: config.py
Author: Marc Zepeda
Created: 2024-12-25
Description: Configuration

Usage:
[CONFIG_FILE]
- load_config(): Load configuration from the file
- save_config(): Save configuration to the file

[Information]
- get_info(): Retrieve information based on id
- set_info(): Store a information based on id  
'''

# Import Packages
import json
import os
from .utils import try_parse, mkdir

# CONFIG_FILE
dir = os.path.expanduser("~/.config/pyMUZ") # Make directory for configuration file
mkdir(dir)
CONFIG_FILE = os.path.join(dir,".config.json") # Define the path for the configuration file

def load_config():
    """
    load_config(): Load configuration from the file
    
    Dependencies: os, json
    """
    if os.path.exists(CONFIG_FILE):
        with open(CONFIG_FILE, "r") as file:
            return json.load(file)
    return {}  # Return empty dict if config file doesn't exist

def save_config(config):
    """
    save_config(): Save configuration to the file
    
    Dependencies: json
    """
    with open(CONFIG_FILE, "w") as file:
        json.dump(config, file, indent=4)

# Information
# Identifiers whose values must never be echoed to the terminal
_SENSITIVE = ("key", "token", "secret", "password", "passwd", "credential")

def _is_sensitive(id: str) -> bool:
    """_is_sensitive(): True if an identifier names a credential"""
    return any(word in str(id).lower() for word in _SENSITIVE)

def _mask(id: str, info):
    """_mask(): redact a value for display if its identifier names a credential"""
    if not _is_sensitive(id) or not isinstance(info, str) or not info:
        return info
    return f"<set: {len(info)} chars, ...{info[-4:]}>" if len(info) > 8 else "<set>"

def _mask_config(config: dict) -> dict:
    """_mask_config(): redact every credential value in a configuration mapping"""
    return {k: (_mask(k, v) if isinstance(v, str) else v) for k, v in config.items()}


def get_info(id: str=None):
    """
    get_info(): Retrieve information based on id
    
    Parameters:
    id (str, optional): identifier from configuration file (Default: None)

    Dependencies: load_config()
    """
    # Get information
    config = load_config()
    info = config.get(id, None)

    # Report on information status
    if info: print(f"Got {id}: {_mask(id, info)}")
    else: print(f"Configuration File:\n{json.dumps(_mask_config(config), indent=4)}")
    return info

def set_info(id: str, info: str | dict | list | set | tuple):
    """
    set_info(): Store a information based on id
    
    Parameters:
    id (str): identifier for configuration file
    info (str | dict | list | set | tuple): information for configuration file

    Dependencies: try_parse(),load_config(),save_config()
    """
    # Parse info
    info = try_parse(info)

    # (Over)write information to configuration file
    config = load_config()
    config[id] = info
    save_config(config)
    print(f"Set {id}: {_mask(id, info)}")

def del_info(id: str):
    """
    del_info(): Delete information based on id
    
    Parameters:
    id (str): identifier for configuration file

    Dependencies: load_config(),save_config()
    """
    # (Over)write information to configuration file
    config = load_config()
    config.pop(id, None)
    save_config(config)
    print(f"Deleted {id}")

def str_dc(dc):
    '''
    str_dc(): Check that all dictionary components are strings

    Parameters:
    dc: recursive object from dictionary
    '''
    if isinstance(dc,dict):
        for key,val in dc.items():
            if isinstance(key,str)==False: TypeError(f"{key} was not a string")
            str_dc(val)
    elif isinstance(dc, str): return
    else: TypeError(f"{dc} was not a string")
