import os
from PIL import Image
import torch
from torch.utils.data import Dataset
import torchvision.transforms as transforms
from test4 import chooose_train_and_test_point,mirror_hsi,train_and_test_data,train_and_test_label

class TrainDataset(Dataset):
    def __init__(self, images_dir, masks_dir, transform=None, mask_transform=None):
        self.images_dir = images_dir
        self.masks_dir = masks_dir
        self.image_names = sorted(os.listdir(images_dir))
        self.mask_names = sorted(os.listdir(masks_dir))

    def __len__(self):
        return len(self.image_names)

    def __getitem__(self, idx):
        # Load image
        img_path = os.path.join(self.images_dir, self.image_names[idx])
        mask_path = os.path.join(self.masks_dir, self.mask_names[idx])

        # input = Image.open(img_path)
        # label = Image.open(mask_path)


        label = rxr.open_rasterio(mask_path)
        label = label.transpose("y", "x", "band").values
        
        input = rxr.open_rasterio(img_path)
        input = input.transpose("y", "x", "band").values
        
        TR=label
        TE=label
        height, width, band = input.shape

        input_normalize = np.zeros(input.shape)
        for i in range(input.shape[2]):
            input_max = np.max(input[:,:,i])
            input_min = np.min(input[:,:,i])
            if (input_max-input_min)!=0:
                input_normalize[:,:,i] = (input[:,:,i]-input_min)/(input_max-input_min)
            else :
                input_normalize[:,:,i]=input[:,:,i]

        
        num_classes = int(np.max(label)+1)

        
        total_pos_train, total_pos_test, total_pos_true, number_train, number_test, number_true = chooose_train_and_test_point(TR, TE, label, num_classes)
        mirror_image = mirror_hsi(height, width, band, input_normalize, patch=7)

        x_train_band, x_test_band, x_true_band = train_and_test_data(mirror_image, band, total_pos_train, total_pos_test, total_pos_true, patch=7, band_patch=3)
        y_train, y_test, y_true = train_and_test_label(number_train, number_test, number_true, num_classes)
        
        x_train=torch.from_numpy(x_train_band.transpose(0,2,1)).type(torch.FloatTensor) #[695, 200, 7, 7]
        y_train=torch.from_numpy(y_train).type(torch.LongTensor) #[695]        


        return x_train, y_train, height, width, band, num_classes




