"""Access the Windows Common Item Dialog without a Tcl/Tk runtime."""

import ctypes
from ctypes import wintypes
from enum import IntFlag
from uuid import UUID


class _GUID(ctypes.Structure):
    _fields_ = [
        ("data1", wintypes.DWORD), ("data2", wintypes.WORD), ("data3", wintypes.WORD),
        ("data4", ctypes.c_ubyte * 8),
    ]


class _FileType(ctypes.Structure):
    _fields_ = [("name", wintypes.LPCWSTR), ("pattern", wintypes.LPCWSTR)]


class _Options(IntFlag):
    OVERWRITE_PROMPT = 0x2
    PICK_FOLDERS = 0x20
    FORCE_FILESYSTEM = 0x40
    NO_TEST_FILE_CREATE = 0x10000


_CLSID_OPEN = "dc1c5a9c-e88a-4dde-a5a1-60f82a20aef7"
_IID_OPEN = "d57c7288-d4ad-4768-be02-9d969532d960"
_CLSID_SAVE = "c0b4e2f3-ba21-4773-8dba-335ec946eb8b"
_IID_SAVE = "84bccd23-5fde-4cdb-aea4-af64b83d78ab"
_IID_SHELL_ITEM = "43826d1e-e718-42ee-bc55-a1e261c37bfe"
_CANCELLED = 0x800704C7
_FILESYSTEM_PATH = 0x80058000


def _guid(value):
    return _GUID.from_buffer_copy(UUID(value).bytes_le)


def _check_error(result):
    if result < 0:
        raise ctypes.WinError(result)


def _invoke(interface, slot, arg_types, *args, result_type=wintypes.LONG):
    # Slots follow the published IUnknown, IFileDialog, and IShellItem interfaces.
    table = ctypes.cast(interface, ctypes.POINTER(ctypes.POINTER(ctypes.c_void_p))).contents
    method = ctypes.WINFUNCTYPE(result_type, ctypes.c_void_p, *arg_types)(table[slot])
    return method(interface, *args)


def _release(interface):
    if interface:
        _invoke(interface, 2, (), result_type=wintypes.ULONG)  # IUnknown::Release


def choose_windows_path(label, folder, *, pick_folders=False, save=False, folder_name=False,
                        initial_name="", file_types=()):
    """Choose a filesystem path using IFileOpenDialog or IFileSaveDialog."""
    ole32 = ctypes.WinDLL("ole32")
    shell32 = ctypes.WinDLL("shell32")
    ole32.CoInitializeEx.argtypes = (ctypes.c_void_p, wintypes.DWORD)
    ole32.CoUninitialize.restype = None
    ole32.CoCreateInstance.argtypes = (
        ctypes.POINTER(_GUID), ctypes.c_void_p, wintypes.DWORD, ctypes.POINTER(_GUID),
        ctypes.POINTER(ctypes.c_void_p),
    )
    ole32.CoTaskMemFree.argtypes = (ctypes.c_void_p,)
    ole32.CoTaskMemFree.restype = None
    shell32.SHCreateItemFromParsingName.argtypes = (
        wintypes.LPCWSTR, ctypes.c_void_p, ctypes.POINTER(_GUID), ctypes.POINTER(ctypes.c_void_p),
    )
    dialog, initial_folder, selected_item, path = (ctypes.c_void_p() for _ in range(4))
    _check_error(ole32.CoInitializeEx(None, 2))  # Single-threaded apartment
    try:
        clsid, iid = (_CLSID_SAVE, _IID_SAVE) if save else (_CLSID_OPEN, _IID_OPEN)
        _check_error(ole32.CoCreateInstance(ctypes.byref(_guid(clsid)), None, 1, ctypes.byref(_guid(iid)),
                                           ctypes.byref(dialog)))
        options = wintypes.DWORD()
        _check_error(_invoke(dialog, 10, (ctypes.POINTER(wintypes.DWORD),), ctypes.byref(options)))  # GetOptions
        flags = _Options(options.value) | _Options.FORCE_FILESYSTEM
        if pick_folders:
            flags |= _Options.PICK_FOLDERS
        if folder_name:
            flags = int(flags | _Options.NO_TEST_FILE_CREATE) & ~int(_Options.OVERWRITE_PROMPT)
        _check_error(_invoke(dialog, 9, (wintypes.DWORD,), flags))  # SetOptions
        _check_error(_invoke(dialog, 17, (wintypes.LPCWSTR,), label))  # SetTitle
        _check_error(shell32.SHCreateItemFromParsingName(str(folder), None, ctypes.byref(_guid(_IID_SHELL_ITEM)),
                                                        ctypes.byref(initial_folder)))
        _check_error(_invoke(dialog, 12, (ctypes.c_void_p,), initial_folder))  # SetFolder
        if folder_name:
            _check_error(_invoke(dialog, 18, (wintypes.LPCWSTR,), "Use folder name"))  # SetOkButtonLabel
            _check_error(_invoke(dialog, 19, (wintypes.LPCWSTR,), "Folder name:"))  # SetFileNameLabel
        if initial_name:
            _check_error(_invoke(dialog, 15, (wintypes.LPCWSTR,), initial_name))  # SetFileName
        if file_types:
            filters = (_FileType * len(file_types))(*(
                _FileType(name, pattern.replace(" ", ";")) for name, pattern in file_types
            ))
            _check_error(_invoke(dialog, 4, (wintypes.UINT, ctypes.POINTER(_FileType)), len(filters), filters))
        result = _invoke(dialog, 3, (wintypes.HWND,), None)  # IModalWindow::Show
        if result & 0xFFFFFFFF == _CANCELLED:
            return None
        _check_error(result)
        _check_error(_invoke(dialog, 20, (ctypes.POINTER(ctypes.c_void_p),), ctypes.byref(selected_item)))
        _check_error(_invoke(selected_item, 5, (wintypes.DWORD, ctypes.POINTER(ctypes.c_void_p)),
                             _FILESYSTEM_PATH, ctypes.byref(path)))  # IShellItem::GetDisplayName
        return ctypes.wstring_at(path)
    finally:
        if path:
            ole32.CoTaskMemFree(path)
        for interface in (selected_item, initial_folder, dialog):
            _release(interface)
        ole32.CoUninitialize()
